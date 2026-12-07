"""The contract between the engine and `console/console.py`.

`docs/gui-design.md` names this file specifically, and it exists for one reason:
the console reads names and shapes out of metaannot, and if that coupling drifts
nothing at run time notices — the console simply starts describing a run that is
not happening. So every name and every shape it reads is pinned here, against
`describe --json` and against a real run's own files, not against a docstring.

Three things it asserts that no other test can:

1. **The console never writes into a results directory.** By AST scan (the only
   write-mode open in the file is the socket lock, in the console's own runtime
   directory) and empirically: a real results directory is snapshotted, every
   route is served, and the snapshot must be identical afterwards.
2. **The console never imports metaannot.** It shells out to `describe --json`.
3. **The file names come from `describe --json` by relpath**, not from string
   literals. `.metaannot_state.json` appears nowhere in the console's source.
"""
import ast
import hashlib
import http.client
import io
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import tempfile
import threading
import time

import pytest

from conftest import CONSOLE_PY, METAANNOT_PY, ROOT, build_project


# ----------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------

def describe(*args):
    """`describe --json`, parsed from stdout alone."""
    proc = subprocess.run([sys.executable, METAANNOT_PY, "describe", "--json",
                           *args], capture_output=True, text=True, cwd=ROOT,
                          timeout=300)
    assert proc.returncode == 0, proc.stderr
    return json.loads(proc.stdout)


def snapshot(root):
    """Every path under `root`, with everything but its access time.

    atime is excluded deliberately and is the one thing reading does change —
    `cat` changes it too. Size, mtime, ctime, inode and mode are what a write
    would move, and a new or removed file shows up as a changed key set.
    """
    out = {}
    for dirpath, dirnames, filenames in os.walk(root):
        for name in list(dirnames) + list(filenames):
            path = os.path.join(dirpath, name)
            st = os.lstat(path)
            out[os.path.relpath(path, root)] = (
                st.st_size, st.st_mtime_ns, st.st_ctime_ns, st.st_ino,
                st.st_mode, st.st_nlink)
    return out


class UnixConn(http.client.HTTPConnection):
    """http.client over an AF_UNIX socket — what `ssh -L` gives the browser."""

    def __init__(self, path):
        http.client.HTTPConnection.__init__(self, "localhost")
        self._path = path

    def connect(self):
        self.sock = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
        self.sock.settimeout(30)
        self.sock.connect(self._path)


@pytest.fixture
def short_sock(serving):
    """A socket path short enough for sun_path - and, through `serving`, a
    skip where the console would refuse to bind one at all.

    pytest's tmp_path is 100+ characters deep on macOS, and AF_UNIX allows 104
    there and 108 on Linux — which is exactly why the console checks the length
    and says so instead of failing at bind(). The tests need a short directory
    of their own, so /tmp it is.
    """
    d = tempfile.mkdtemp(prefix="mac", dir="/tmp")
    try:
        yield os.path.join(d, "s.sock")
    finally:
        shutil.rmtree(d, ignore_errors=True)


@pytest.fixture
def ran(tmp_path, cli):
    """A results directory a real run actually produced."""
    project = build_project(tmp_path / "proj")
    cli("run", "--config", os.path.join(str(tmp_path / "proj"), "config.yaml"),
        cwd=str(tmp_path / "proj"))
    return os.path.join(str(tmp_path / "proj"), "results")


def source():
    with open(CONSOLE_PY, encoding="utf-8") as fh:
        return fh.read()


# ----------------------------------------------------------------------
# the document itself
# ----------------------------------------------------------------------

def test_describe_json_is_on_stdout_and_creates_nothing(tmp_path):
    """The console parses stdout only, and asking what metaannot is must not
    make a results directory."""
    project = build_project(tmp_path / "p")
    root = str(tmp_path / "p")
    before = snapshot(root)
    proc = subprocess.run([sys.executable, METAANNOT_PY, "describe", "--json",
                           "--config", os.path.join(root, "config.yaml")],
                          capture_output=True, text=True, cwd=root, timeout=300)
    assert proc.returncode == 0, proc.stderr
    json.loads(proc.stdout)                       # stdout alone must parse
    assert snapshot(root) == before
    assert not os.path.exists(os.path.join(root, "results"))


def test_the_keys_the_console_reads_are_all_present():
    doc = describe()
    for key in ("describe_version", "metaannot_version", "metaannot_source",
                "signature_version", "generated", "host", "config",
                "default_config", "paths", "run_key", "stage_names", "stages"):
        assert key in doc, key
    for key in ("results_dir", "state", "log", "lock", "effective_config"):
        assert key in doc["paths"], key
    assert isinstance(doc["config"]["run"], dict)
    assert isinstance(doc["default_config"]["heartbeat_s"], (int, float))


def test_every_stage_carries_the_fields_the_table_renders():
    doc = describe()
    names = set(doc["stage_names"])
    assert len(doc["stages"]) == len(doc["stage_names"]) == 21
    for st in doc["stages"]:
        assert set(st) >= {"name", "enabled", "deps", "keys", "gpu",
                           "empty_ok", "outputs"}
        assert st["name"] in names
        assert set(st["deps"]) <= names, st["name"]
        # `enabled` is a key into config["run"], or None for the two stages
        # that have no flag and always run. The console renders "not enabled:
        # run.<key>" off exactly this.
        assert st["enabled"] is None or st["enabled"] in doc["config"]["run"]
        assert isinstance(st["gpu"], bool) and isinstance(st["empty_ok"], bool)


def test_the_stage_graph_is_acyclic_and_in_topological_order():
    """The console renders the table in `stages` order and derives WAIT from
    `deps`; both are nonsense if a stage precedes one it depends on."""
    seen = set()
    for st in describe()["stages"]:
        assert set(st["deps"]) <= seen, st["name"]
        seen.add(st["name"])


def test_every_stage_output_lives_under_the_results_directory():
    """The console remaps outputs onto each project by relpath against
    `paths.results_dir`. An output outside it could not be remapped, and the
    console drops such a row rather than guessing at a path."""
    doc = describe()
    root = doc["paths"]["results_dir"]
    for st in doc["stages"]:
        for out in st["outputs"]:
            rel = os.path.relpath(out, root)
            assert not rel.startswith(os.pardir), (st["name"], out)


# ----------------------------------------------------------------------
# the names, derived rather than typed
# ----------------------------------------------------------------------

def test_the_four_file_names_come_from_describe_not_from_literals(console):
    doc = describe()
    contract = console.Contract(doc)
    root = doc["paths"]["results_dir"]
    assert contract.state_name == os.path.relpath(doc["paths"]["state"], root)
    assert contract.log_name == os.path.relpath(doc["paths"]["log"], root)
    assert contract.lock_name == os.path.relpath(doc["paths"]["lock"], root)
    assert contract.effective_name == os.path.relpath(
        doc["paths"]["effective_config"], root)
    # What they happen to be today. If the engine moves one, this line is the
    # only thing in the repository that has to change - the console follows.
    assert contract.state_name == ".metaannot_state.json"
    assert contract.log_name == "metaannot.log"
    assert contract.lock_name == ".metaannot.lock"
    assert contract.effective_name == "config.effective.yaml"


def test_the_console_source_hard_codes_none_of_those_names():
    """The assertion that makes the coupling real: if any of these strings were
    typed into the console, the test above would keep passing while the console
    quietly stopped following the engine."""
    # Comments and prose may name them - the module docstring does. Code may
    # not, and ast.parse leaves only the strings the code actually evaluates.
    names = {".metaannot_state.json", "metaannot.log", ".metaannot.lock",
             "config.effective.yaml"}
    for node in ast.walk(ast.parse(source())):
        if isinstance(node, ast.Constant) and node.value in names:
            raise AssertionError("console/console.py contains the literal %r; "
                                 "it must come from describe --json"
                                 % node.value)


def test_the_run_key_and_run_record_are_what_the_console_reads(console, ran):
    """A real run's own state file, against the console's Contract."""
    contract = console.Contract(describe())
    with open(os.path.join(ran, contract.state_name)) as fh:
        state = json.load(fh)
    assert contract.run_key in state
    run = state[contract.run_key]
    for field in ("run_id", "version", "source_sha256", "config_path", "argv",
                  "host", "pid", "started", "last_seen", "last_seen_epoch",
                  "heartbeat_s", "finished", "final_status"):
        assert field in run, field
    assert isinstance(run["last_seen_epoch"], float)
    assert isinstance(run["heartbeat_s"], (int, float))
    assert run["final_status"] in ("running", "ok", "failed", "interrupted")
    # The run key is not a stage, and the console must never render it as one.
    assert contract.run_key not in contract.stage_names


def test_the_build_digest_the_console_compares_is_the_one_the_engine_records(
        console, ran):
    """Both halves of the comparison, read from what the REAL engine emits.

    `describe --json` on one side, the state file a real run wrote on the
    other, and each handed to the console's own readers. The run and the
    describe are the same metaannot.py here, so the console has to conclude
    `same` - and it can only get there by reading the key the engine writes,
    on both sides, in the shape the engine writes it. Rename either key in
    either program and that side reads as absent, the outcome becomes
    `uncompared`, and this fails; so does an engine that starts writing the
    digest in a form the console's reader turns away.
    """
    with open(METAANNOT_PY, "rb") as fh:
        want = hashlib.sha256(fh.read()).hexdigest()
    doc = describe()
    contract = console.Contract(doc)
    assert doc["metaannot_source"] == want
    assert contract.source == ("ok", want)
    assert contract.facts()["metaannot_source"] == want

    with open(os.path.join(ran, contract.state_name)) as fh:
        run = json.load(fh)[contract.run_key]
    assert run["source_sha256"] == want
    assert console.build_digest(run, "source_sha256") == ("ok", want)

    # and end to end, through the same call the page makes
    project = console.Project(0, ran, contract)
    build = console.project_view(project, sys.executable, METAANNOT_PY,
                                 log=False)["build"]
    assert (build["digests"], build["versions"], build["text"]) == \
        ("same", "same", None), build


def test_the_abbreviation_on_the_page_is_the_one_in_the_engines_own_banner(
        console, ma, ran):
    """The header prints the front of the digest and so does the first line
    of the log, and they are worth printing only if they are the same token:
    the one on the page is then the one to search the log for. The console
    cannot ask the engine how long its abbreviation is - `describe --json`
    publishes the digest and not that length, and the console does not import
    the engine - so the length is a literal in each file and this is what
    holds the two together, against the line a real run wrote."""
    contract = console.Contract(describe())
    with open(os.path.join(ran, contract.state_name)) as fh:
        run = json.load(fh)[contract.run_key]
    label = console.digest_label(console.build_digest(run, "source_sha256"))
    assert label == "source " + run["source_sha256"][:console.DIGEST_SHORT]
    with open(os.path.join(ran, contract.log_name), encoding="utf-8") as fh:
        log = fh.read()
    assert "metaannot %s starting (%s)" % (run["version"], label) in log
    assert console.DIGEST_SHORT == ma.SOURCE_DIGEST_SHORT


def test_the_engines_word_for_a_source_it_could_not_read_is_never_a_digest(
        console, ma, tmp_path, monkeypatch):
    """`source_digest()` answers with a word, and deliberately not with
    something hash-shaped, when it cannot read its own file. The console has
    to keep that distinction rather than undo it: the word is not a digest to
    compare, and it is not the absence of the key either, which means only
    that the record is older than the key."""
    monkeypatch.setattr(ma, "_SOURCE_DIGEST", None)
    monkeypatch.setattr(ma, "__file__", str(tmp_path / "not-here.py"))
    word = ma.source_digest()
    assert console.build_digest({"source_sha256": word}, "source_sha256") == \
        ("unusable", repr(word))
    assert console.build_digest({}, "source_sha256") == ("absent", None)


def test_the_stage_record_shapes_are_what_the_table_renders(console, ran):
    """`ok` records carry seconds and finished and NO started — the console
    shows a duration from `seconds` and refuses to invent a start time.

    The exact key set moved once, deliberately, when the state file stopped
    being written from one process's snapshot: `run_id` says WHICH run wrote
    the record, which is what makes a document two runs have both written into
    auditable rather than inferred from timestamps. It is additive, it is read
    with `.get()` on the console side, and it is not a status — the vocabulary
    test below is unmoved. The assertion stays EXACT so that the next field
    cannot arrive without this being read again.

    It has not moved since, and the one change that came closest is worth
    recording here because the next reader will look for it. The check that
    reports a `cached` stage whose declared output was written after the record
    describing it was deliberately built with NO new key: it dates the file
    against the `finished` stamp every `ok` record has always carried, so this
    assertion did not have to move, an earlier build's results directory needs
    no migration, and the console reads exactly what it read before. The
    alternative considered was an `outputs` list of per-file sizes in the
    record, which would have widened this set to admit a nested value into a
    record whose every other value is a scalar. It was not taken.
    """
    contract = console.Contract(describe())
    with open(os.path.join(ran, contract.state_name)) as fh:
        state = json.load(fh)
    done = [v for k, v in state.items() if k != contract.run_key]
    assert done, "the fixture run recorded no stages"
    for rec in done:
        assert rec["status"] in ("running", "ok", "adopted", "failed")
        if rec["status"] == "ok":
            assert set(rec) == {"signature", "status", "seconds", "finished",
                                "run_id"}
            assert "started" not in rec
            assert rec["run_id"] == state[contract.run_key]["run_id"], \
                "a record written by this run has to name this run"


def test_the_statuses_the_console_knows_are_the_statuses_the_engine_writes():
    """Grepped out of the engine, so a fifth status cannot appear without this
    test failing. The console renders an unknown status as `?`, but it should
    not have to."""
    with open(METAANNOT_PY, encoding="utf-8") as fh:
        engine = fh.read()
    written = set(re.findall(r'"status":\s*"(\w+)"', engine))
    assert written == {"running", "ok", "adopted", "failed"}, written


def test_the_lock_file_holds_what_the_heartbeat_block_prints(console, ma,
                                                             tmp_path):
    lock = ma.ResultsLock(str(tmp_path / "lk"))
    with lock:
        with open(str(tmp_path / "lk")) as fh:
            token = json.load(fh)
    assert set(token) == {"pid", "host", "started"}
    view = console.lock_view(
        type("P", (), {"lock_path": str(tmp_path / "lk")})())
    assert view["held"] is False          # released on exit; nothing holds it


def test_the_log_prefix_the_console_parses_is_the_prefix_the_engine_writes(
        console, ma, tmp_path, monkeypatch):
    """LOG_LINE_RE has to survive the real `[%7.1fs] LEVEL      tag | ` shape,
    the tagless form, and a continuation line padded with spaces."""
    path = str(tmp_path / "l.log")
    monkeypatch.setattr(ma, "_LOGFH", open(path, "w", encoding="utf-8"))
    ma.log("plain and untagged")
    ma.set_log_context("interpro")
    ma.log("two\nlines", "WARN")
    ma.set_log_context(None)
    ma._LOGFH.close()
    with open(path) as fh:
        lines = console.parse_log(fh.read())
    assert [l["level"] for l in lines] == ["INFO", "WARN", "WARN"]
    assert lines[1]["stage"] == "interpro"
    assert lines[0]["stage"] == ""
    assert lines[2].get("cont") is True    # the continuation keeps the level


def test_the_cost_the_console_ranks_by_is_the_rank_the_scheduler_leads_with(
        console, ma):
    """The console annotates its NEXT rows with the engine's dispatch order,
    and it takes that order from `describe --json` - the fields the engine
    emits "so a front end can order or annotate the table the same way".

    THE COUPLING IS EXACT, and it is asserted as a whole order rather than as
    invariants about it. `stage_priority` returns `(cost, order_s)` - the cost
    rank, then the stage's seconds on the release's reference run - because
    the rank alone is a three-level ordinal on which ELEVEN stages tie, so it
    orders none of the hours class and a sort on it falls back to table order.
    A console reading only the rank could still order the ranks correctly and
    then present a within-rank order that was its own, with the same
    confidence as a correct one: it would say the engine ranked several ready
    stages ahead of interpro when the engine ranked none.

    The console reads both fields now, so the whole order is comparable again
    and is compared: the page's order over a ready set is
    `sorted(ready, key=stage_priority, reverse=True)`, stage for stage. That
    is the assertion this test carried originally, and the reason it carried
    it is unchanged - the day a stage's cost or its reference seconds change,
    or the day the scheduler stops sorting by them, the console must move with
    it rather than carry on annotating a queue that is no longer there.

    The between-rank invariant is kept beside it rather than dropped, because
    it is the half that must hold even when a duration is wrong: no seconds,
    however stale or however hand-edited in a fork, may move a stage out of
    its class.
    """
    contract = console.Contract(describe())
    cost = {st["name"]: st["cost"] for st in contract.stages}
    order_s = {st["name"]: st["order_s"] for st in contract.stages}
    for name, value in cost.items():
        assert value == ma.STAGE_COSTS[name], name
        assert order_s[name] == ma.STAGE_ORDER_S[name], name
    # every stage, for both keys, so the ranking is never a partial sort over
    # a missing one
    assert all(v is not None for v in cost.values())
    assert all(v is not None for v in order_s.values())

    ready = ["dbcan", "diamond", "cluster", "ncbifam", "kofam", "interpro"]
    rows = [{"name": n, "state": "next", "detail": "", "ahead": [],
             "cost": cost[n], "order_s": order_s[n]} for n in ready]
    console.rank_ready(rows)
    # `ahead` IS the rank: the stage with none ahead of it is dispatched first.
    console_order = [r["name"]
                     for r in sorted(rows, key=lambda r: len(r["ahead"]))]
    engine_order = sorted(ready, key=ma.stage_priority, reverse=True)

    # THE WHOLE ORDER, stage for stage. This is the assertion that was split
    # out while the console read one key, and it is the point of the change
    # that put it back.
    assert console_order == engine_order, (console_order, engine_order)
    # and it really is interpro first out of this set, which is the case the
    # rank alone could not produce: interpro sits behind other cost-3 stages
    # in table order, so a sort on the rank alone leaves it behind them.
    assert console_order[0] == "interpro", console_order

    # The between-rank invariant, kept because it must hold even when a
    # duration is wrong: no seconds may move a stage out of its class.
    for a in ready:
        for b in ready:
            if ma.stage_cost(a) > ma.stage_cost(b):
                assert console_order.index(a) < console_order.index(b), (a, b)
    assert [cost[n] for n in console_order] == \
        sorted([cost[n] for n in console_order], reverse=True)


def test_the_contract_carries_the_tie_break_without_reading_a_results_dir(
        console, ma):
    """`order_s` is in `describe --json`, and that is why the console can agree.

    The engine's within-rank order is a static property of the release - the
    seconds beside each `cost` in STAGES - which is the whole reason it can be
    published in this document at all. A per-directory figure could not be:
    `describe()` takes a config and a Paths and NO state, and its two halves
    are documented as static-per-release and true-of-this-machine-right-now,
    so a scheduler that ranked by what some results directory recorded would
    have nothing to publish here. The console could still reach that order -
    it already reads `seconds` off each record in stage_rows(), which holds
    the state document - but only by re-deriving the engine's trust rules
    about which records to believe, in a second place. A release-static order
    needs none of that: read two fields and sort.

    So this pins the contract rather than the console: both fields are there,
    for every stage, with the engine's own values, and a reader that sorts by
    the pair reproduces the engine's dispatch order from the document alone.
    The test above pins that the console in this repository does exactly that;
    this one stays separate because the CONTRACT has to carry the order for
    any front end, including the ones not in this tree.
    """
    doc = describe()
    contract = console.Contract(doc)
    order_s = {st["name"]: st["order_s"] for st in doc["stages"]}
    assert order_s == dict(ma.STAGE_ORDER_S)
    assert all(isinstance(v, int) and v > 0 for v in order_s.values())
    # a reader with nothing but this document, and the order it produces:
    # exactly the engine's, ties and all
    ready = ["dbcan", "diamond", "cluster", "ncbifam", "kofam", "interpro"]
    cost = {st["name"]: st["cost"] for st in contract.stages}
    taught = sorted(ready, key=lambda n: (cost[n], order_s[n]), reverse=True)
    engine = sorted(ready, key=ma.stage_priority, reverse=True)
    assert taught == engine
    assert taught[0] == "interpro", taught


def test_a_running_record_carries_a_start_and_never_a_finish():
    """Which run a record belongs to is one timestamp comparison, and for a
    record left behind by mark_running() the only timestamp there is is
    `started`. Comparing `finished` alone made every such record this run's,
    however old it was - so the shape mark_running writes is pinned here.
    """
    with open(METAANNOT_PY, encoding="utf-8") as fh:
        engine = fh.read()
    body = engine.split("def mark_running(", 1)[1].split("\n    def ", 1)[0]
    assert '"status": "running"' in body
    assert '"started": time.strftime' in body
    assert '"finished"' not in body


def test_heartbeat_seconds_are_read_from_the_record_not_assumed(console):
    """The engine writes `heartbeat_s` into `_run` precisely so a reader need
    not know its defaults; the console's bands are computed from it."""
    now = time.time()
    slow = {"final_status": "running", "heartbeat_s": 600,
            "last_seen_epoch": now - 900, "started": "2026-01-01T00:00:00"}
    fast = dict(slow, heartbeat_s=1)
    assert console.heartbeat_view(slow, now, None)["band"] == "fresh"
    assert console.heartbeat_view(fast, now, None)["band"] == "long"


def test_the_engine_does_not_claim_nobody_reads_heartbeat_s(console):
    """The scope of a claim is part of the claim.

    metaannot.py's comment on `heartbeat_s` said "nothing in this file reads it
    back", which was true; correcting a different error in the same comment
    widened it to "nothing ANYWHERE reads `_run.heartbeat_s` and decides
    something on it", which is false - the test above is the console doing
    exactly that, and `0`, the engine's documented way of turning the heartbeat
    off, gets a band and a sentence of its own.

    So this pins both halves against each other: the console really does decide
    on the field, and the engine's comment really is scoped to the engine. A
    reader of that comment who concluded the number is free to change is the
    person this protects.
    """
    now = time.time()
    rec = {"final_status": "running", "heartbeat_s": 0,
           "last_seen_epoch": now - 900, "started": "2026-01-01T00:00:00"}
    off = console.heartbeat_view(rec, now, None)
    rated = console.heartbeat_view(dict(rec, heartbeat_s=30), now, None)
    assert off["band"] != rated["band"] and off["verdict"] != rated["verdict"], \
        "`heartbeat_s: 0` in the record must not read the same as a cadence"

    src = io.open(METAANNOT_PY, encoding="utf-8").read()
    assert "Nothing IN THIS FILE reads" in src, \
        "the heartbeat_s comment no longer scopes its claim to this file"
    assert "Nothing anywhere reads" not in src, \
        "the heartbeat_s comment claims more than this codebase can check"


# ----------------------------------------------------------------------
# read-only, and no import of the engine
# ----------------------------------------------------------------------

def test_the_console_never_imports_metaannot():
    tree = ast.parse(source())
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                assert "metaannot" not in a.name
        if isinstance(node, ast.ImportFrom):
            assert "metaannot" not in (node.module or "")
    assert "import metaannot" not in source()
    assert "importlib" not in source(), "no back door either"


# Standard-library modules that are simply not there on some platform. A
# module the console imports may fail to import here ONLY if it is named in
# this tuple and the console itself imports it under `except ImportError`.
ABSENT_SOMEWHERE = ("fcntl",)


def test_the_console_imports_only_the_standard_library():
    """One file, deployable by scp, with no pip install behind it.

    THIS TEST IMPORTED fcntl ITSELF, so on Windows it failed whatever the
    console did - guarding the console's import would have left it red. A
    module that is not importable here now passes only by name, from the tuple
    above, and only where the console guards it; anything else that will not
    import is still a failure, which is what stops "tolerate ImportError" from
    letting a missing third-party package through.
    """
    tree = ast.parse(source())
    mods, guarded = set(), set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            mods |= {a.name.split(".")[0] for a in node.names}
        if isinstance(node, ast.ImportFrom):
            assert node.level == 0, "no relative imports: there is no package"
            mods.add((node.module or "").split(".")[0])
        if isinstance(node, ast.Try) and any(
                getattr(h.type, "id", None) == "ImportError"
                for h in node.handlers):
            guarded |= {a.name.split(".")[0] for stmt in node.body
                        if isinstance(stmt, ast.Import) for a in stmt.names}
    stdlib = os.path.dirname(os.__file__)
    for name in sorted(mods):
        if name in sys.builtin_module_names:
            continue
        try:
            mod = __import__(name)
        except ImportError:
            assert name in ABSENT_SOMEWHERE and name in guarded, (
                "%s does not import here. Either it is not standard library, "
                "or the console imports it with no `except ImportError`."
                % name)
            # Where the interpreter can name its own standard library, ask it.
            known = getattr(sys, "stdlib_module_names", None)
            assert known is None or name in known, name
            continue
        path = getattr(mod, "__file__", "") or ""
        assert path.startswith(stdlib), "%s is not stdlib: %s" % (name, path)
        assert "site-packages" not in path


def test_the_only_write_mode_open_is_the_socket_lock():
    """Layer one of the read-only guarantee, where a reviewer can see it.

    Every reader in the console uses os.open(..., os.O_RDONLY). The single
    exception is take_socket_name(), which creates a flock beside the socket in
    the console's own runtime directory — never in a results directory.
    """
    tree = ast.parse(source())
    offenders = []
    for func in ast.walk(tree):
        if not isinstance(func, ast.FunctionDef):
            continue
        for node in ast.walk(func):
            if not isinstance(node, ast.Call):
                continue
            name = getattr(node.func, "id", None) or getattr(node.func, "attr",
                                                             None)
            if name not in ("open", "makedirs", "mkdir", "remove", "unlink",
                            "rename", "replace", "chmod", "chown", "utime",
                            "truncate", "mkfifo", "symlink", "link", "rmdir"):
                continue
            if name == "open":
                flags = ast.dump(node.args[1]) if len(node.args) > 1 else ""
                if "O_RDONLY" in flags and "O_CREAT" not in flags:
                    continue
            offenders.append((func.name, name))
    assert sorted(set(offenders)) == [
        # os.mkdir, and one component: os.makedirs made the parent of an
        # explicit --socket, so the console could CREATE a results directory,
        # and it applies its mode to the leaf alone, so the intermediates came
        # out 0777 & ~umask. Nothing here creates a directory for a path the
        # operator named — see socket_path().
        ("ensure_private_dir", "mkdir"),    # the console's own runtime dir
        ("serve", "unlink"),                # its own socket, on shutdown
        ("take_socket_name", "open"),       # the flock beside the socket
        ("take_socket_name", "unlink"),     # a stale socket of its own
    ], sorted(set(offenders))


def test_the_console_never_chmods_anything():
    """The socket is 0700 because bind() runs under umask 0o077, not because
    something widened it and narrowed it again. A chmod call anywhere in the
    file would mean such a window existed."""
    for node in ast.walk(ast.parse(source())):
        if isinstance(node, ast.Call):
            name = (getattr(node.func, "id", None)
                    or getattr(node.func, "attr", None))
            assert name not in ("chmod", "fchmod", "lchmod")


def test_serving_every_route_changes_nothing_in_a_results_directory(
        console, ran, short_sock):
    """Layer three, and the one that would catch a write no reviewer spotted.

    A results directory a real run produced, snapshotted, then every route the
    console serves — index, project page, both fragments, all four JSON
    endpoints, a log tail at an offset — and snapshotted again.
    """
    args = console.build_parser().parse_args(
        ["--project", ran, "--python", sys.executable,
         "--metaannot", METAANNOT_PY])
    con = console.build(args)
    assert len(con.projects) == 1

    sock = short_sock
    before = snapshot(ran)
    stop, box = threading.Event(), {}
    thread = threading.Thread(
        target=console.serve, args=(con, sock),
        kwargs={"stop": stop, "ready": lambda s: box.setdefault("srv", s)},
        daemon=True)
    thread.start()
    try:
        for _ in range(200):
            if "srv" in box:
                break
            time.sleep(0.02)
        assert "srv" in box, "the server never came up"

        conn = UnixConn(sock)
        for route in ("/", "/?f=1", "/app.css", "/app.js", "/api/contract",
                      "/api/projects", "/p/0", "/p/0?f=1", "/api/project?p=0",
                      "/api/log?p=0", "/api/log?p=0&off=10&id=1:1",
                      "/api/log?p=0&off=999999999&id=nope", "/p/9", "/nope"):
            conn.request("GET", route)
            resp = conn.getresponse()
            body = resp.read()
            assert resp.status in (200, 404), (route, resp.status)
            assert len(body) == int(resp.getheader("Content-Length"))
        conn.close()
    finally:
        stop.set()
        thread.join(10)

    after = snapshot(ran)
    assert after == before, {
        k: (before.get(k), after.get(k))
        for k in set(before) | set(after) if before.get(k) != after.get(k)}
    assert not os.path.exists(sock)         # and it cleaned up after itself


# ----------------------------------------------------------------------
# what the engine will actually run, pinned against the engine
# ----------------------------------------------------------------------

FALSY_CONFIG = """\
proteins_faa: /nowhere/proteins.faa
quant_table: /nowhere/quant.tsv
run:
  pfam: 0
  dbcan:
  interpro: ""
  kofam: []
  ncbifam: false
  eggnog: true
  cluster: yes
"""


def test_off_means_what_the_engine_means_by_off(console, tmp_path):
    """The console had a second source of truth for config semantics: it
    decided OFF with `is False` while metaannot.py decides with plain
    truthiness (`not cfg["run"].get(st["enabled"], False)`). `run.pfam: 0`,
    `: null`, `: ""` and `: []` each made the engine skip a stage the table
    called NEXT. docs/gui-design.md is arranged to prevent exactly this, so
    the agreement is asserted against `describe --json` rather than described.
    """
    cfg = tmp_path / "config.yaml"
    cfg.write_text(FALSY_CONFIG, encoding="utf-8")
    doc = describe("--config", str(cfg))
    run = doc["config"]["run"]
    # The engine's own expression, copied from cmd_describe's summary line.
    engine_on = {st["name"] for st in doc["stages"]
                 if st["enabled"] is None or run.get(st["enabled"])}

    contract = console.Contract(doc)
    rows = console.stage_rows(contract, {}, run, time.time(), False,
                              str(tmp_path))
    console_off = {r["name"] for r in rows if r["state"] == "off"}
    engine_off = {st["name"] for st in doc["stages"]
                  if st["name"] not in engine_on}
    assert console_off == engine_off, {
        "the console calls off but the engine runs":
            sorted(console_off - engine_off),
        "the engine skips but the console does not call off":
            sorted(engine_off - console_off)}
    # and the four falsy shapes are actually in this fixture
    assert {"pfam", "dbcan", "interpro", "kofam"} <= console_off
    assert "emapper" in engine_on and "cluster" in engine_on


def test_the_off_sentence_names_the_value_the_engine_saw(console, tmp_path):
    cfg = tmp_path / "config.yaml"
    cfg.write_text(FALSY_CONFIG, encoding="utf-8")
    doc = describe("--config", str(cfg))
    contract = console.Contract(doc)
    rows = console.stage_rows(contract, {}, doc["config"]["run"], time.time(),
                              False, str(tmp_path))
    by = {r["name"]: r["detail"] for r in rows}
    assert "run.pfam is 0" in by["pfam"]
    assert "run.dbcan is empty" in by["dbcan"]
    assert 'run.interpro is ""' in by["interpro"]
    assert "run.kofam is []" in by["kofam"]
    assert "run.ncbifam is false" in by["ncbifam"]


# ----------------------------------------------------------------------
# how the readers open a file, not just what they open
# ----------------------------------------------------------------------

def test_every_reader_opens_non_blocking_and_checks_it_is_a_regular_file():
    """A FIFO named .metaannot_state.json in one watched directory blocked
    every route the console serves, /app.css included, until it was restarted.
    Both halves of the fix are pinned: O_NONBLOCK so the open returns, and
    S_ISREG on the FD - never on the path, which is a race."""
    tree = ast.parse(source())
    opens = []
    for func in ast.walk(tree):
        if not isinstance(func, ast.FunctionDef):
            continue
        for node in ast.walk(func):
            if (isinstance(node, ast.Call)
                    and getattr(node.func, "attr", None) == "open"
                    and getattr(getattr(node.func, "value", None), "id", None)
                    == "os"):
                opens.append((func.name, ast.dump(node.args[1])
                              if len(node.args) > 1 else ""))
    assert opens, "no os.open in the console at all"
    for name, flags in opens:
        assert "O_NONBLOCK" in flags, "%s opens without O_NONBLOCK" % name
    # THAT LOOP READS A NAME, NOT A VALUE. The read open says `_O_NONBLOCK`
    # now, because `os.O_NONBLOCK` is not an attribute everywhere, and a name
    # bound to 0 satisfied the loop - driven: with `_O_NONBLOCK = 0` this test
    # passed while the FIFO tests in test_console.py hung. So the binding is
    # pinned as well. What is still not visible from here is the flag's VALUE
    # on the platform in hand; where there is an os.mkfifo, those FIFO tests
    # are what fail when it is zero.
    binds = {t.id: ast.dump(node.value) for node in tree.body
             if isinstance(node, ast.Assign) for t in node.targets
             if isinstance(t, ast.Name)}
    for flag in ("O_NONBLOCK", "O_BINARY"):
        want = ast.dump(ast.parse('getattr(os, "%s", 0)' % flag,
                                  mode="eval").body)
        assert binds.get("_" + flag) == want, (
            "_%s is not `getattr(os, %r, 0)`: %s"
            % (flag, flag, binds.get("_" + flag)))
    read = [f for n, f in opens if n == "open_regular"][0]
    assert "_O_BINARY" in read, "the read open does not ask for O_BINARY"
    # exactly one function opens files out of a watched directory
    readers = [n for n, f in opens if "O_CREAT" not in f]
    assert readers == ["open_regular"], readers
    src = source()
    body = src.split("def open_regular", 1)[1].split("\ndef ", 1)[0]
    assert "S_ISREG(st.st_mode)" in body
    assert "os.fstat(fd)" in body


def test_the_socket_lock_is_opened_with_o_nofollow():
    """One flag. Without it the call followed a planted symlink and created a
    file at the attacker's chosen path, owned by the console's uid."""
    src = source()
    body = src.split("def take_socket_name", 1)[1].split("\ndef ", 1)[0]
    assert "O_NOFOLLOW" in body
    assert "S_ISREG" in body


def test_the_runtime_directory_is_checked_with_lstat_as_the_report_claims():
    """The build report states the runtime directory "must lstat as a 0700
    directory this uid owns"; os.stat resolved a planted symlink first and
    validated the target instead."""
    src = source()
    body = src.split("def why_not_private", 1)[1].split("\ndef ", 1)[0]
    assert "lstat_or_none" in body
    assert not re.search(r"(?<!l)stat_or_none", body), "os.stat follows links"
    # and the ancestor walk, which is where the second half of that hole was
    chain = src.split("def exposed_ancestor", 1)[1].split("\ndef ", 1)[0]
    assert "lstat_or_none" in chain
    assert "os.path.realpath" in chain, "a symlink in the chain is not checked"


def test_no_command_string_is_built_from_an_unvalidated_field():
    """`"ps -p %s ..." % pid` straight from the lock file rendered
    `ps -p 21877; rm -rf / -o pid,etime,stat,args` on the served page, under a
    sentence telling the operator to paste it on the pipeline host."""
    src = source()
    body = src.split("def lock_view", 1)[1].split("\ndef ", 1)[0]
    assert "valid_pid(pid)" in body
    assert "%s -o pid" not in body
    assert "%d -o pid" in body


# ----------------------------------------------------------------------
# layer four: the socket itself is never allowed near a results directory
# ----------------------------------------------------------------------

@pytest.mark.usefixtures("serving")
def test_no_socket_can_be_bound_inside_a_watched_directory(console, ran,
                                                           capsys):
    """The AST scan and the snapshot are both blind to this one, which is why
    it survived all three read-only layers: the write is a bind() and an
    O_CREAT of `<socket>.lock`, both at a path the OPERATOR chose, made by a
    function whose docstring already claimed the lock lives "never in a results
    directory".

    Driven through main(), the way the reviewer drove it: the banner must not
    appear, the exit code is the refusal\'s, and the directory is untouched.
    """
    before = snapshot(ran)
    code = console.main([ran, "--socket", os.path.join(ran, "console.sock"),
                         "--metaannot", METAANNOT_PY, "--python",
                         sys.executable])
    out = capsys.readouterr()
    assert code == 2
    assert "read-only. Nothing is written" not in out.out, out.out
    assert "is inside" in out.err
    assert snapshot(ran) == before
    assert not os.path.exists(os.path.join(ran, "console.sock"))
    assert not os.path.exists(os.path.join(ran, "console.sock.lock"))


@pytest.mark.usefixtures("serving")
def test_no_socket_directory_is_created_by_naming_one(console, tmp_path):
    """`--socket <root>/DatasetZ/results/c.sock` created a results directory at
    0700 with a stray lock file in it, which a run started into that path
    afterwards then finds."""
    root = tmp_path / "runs"
    root.mkdir()
    code = console.main(["--root", str(root), "--socket",
                         str(root / "DatasetZ" / "results" / "c.sock"),
                         "--metaannot", METAANNOT_PY, "--python",
                         sys.executable])
    assert code == 2
    assert list(root.iterdir()) == []


UGLY = ("fifo", "dir-for-state", "unreadable", "corrupt", "failed", "empty")


def build_ugly(root, contract):
    """One results directory of every shape that has broken this console."""
    made = {}
    for kind in UGLY:
        d = os.path.join(root, kind, "results")
        os.makedirs(d)
        made[kind] = d
        with open(os.path.join(d, contract.log_name), "w") as fh:
            fh.write("[    0.0s] INFO  hello\n[    1.0s] FATAL  died\n")
    os.mkfifo(os.path.join(made["fifo"], contract.state_name))
    os.mkdir(os.path.join(made["dir-for-state"], contract.state_name))
    with open(os.path.join(made["corrupt"], contract.state_name), "w") as fh:
        fh.write("{ this is not json")
    with open(os.path.join(made["empty"], contract.state_name), "w") as fh:
        fh.write("")
    now = time.time()
    stamp = time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(now - 7200))
    with open(os.path.join(made["failed"], contract.state_name), "w") as fh:
        json.dump({contract.run_key: {
            "run_id": "r", "version": "0.3.0", "host": "elsewhere", "pid": 3,
            "started": time.strftime("%Y-%m-%dT%H:%M:%S",
                                     time.localtime(now - 86400)),
            "last_seen_epoch": now - 4 * 3600, "heartbeat_s": 30,
            "finished": None, "final_status": "running"},
            "esmfold": {"signature": None, "status": "failed",
                        "error": "CUDA out of memory", "finished": stamp}}, fh)
    with open(os.path.join(made["failed"], contract.lock_name), "w") as fh:
        json.dump({"pid": "0021877", "host": "elsewhere",
                   "started": stamp}, fh)
    os.chmod(made["unreadable"], 0o000)
    return made


def test_serving_every_route_changes_nothing_in_the_ugly_directories(
        console, tmp_path, short_sock):
    """The layer the reviewer called "the one that would catch a write no
    reviewer spotted", widened past the one --project and the fourteen routes
    it was written with.

    Every shape that has broken this console at once - a FIFO in place of a
    state file, a directory in place of one, a mode-000 results directory, a
    corrupt state file, an empty one, a failed stage under a stale heartbeat -
    discovered through --root so the rescan path runs too, and /api/log at a
    real prior offset rather than a made-up one.
    """
    contract = console.Contract(describe())
    root = str(tmp_path / "runs")
    os.makedirs(root)
    made = build_ugly(root, contract)
    args = console.build_parser().parse_args(
        ["--root", root, "--python", sys.executable, "--metaannot",
         METAANNOT_PY])
    con = console.build(args)
    assert len(con.projects) == len(UGLY), [p.path for p in con.projects]

    before = snapshot(root)
    stop, box, after = threading.Event(), {}, None
    thread = threading.Thread(
        target=console.serve, args=(con, short_sock),
        kwargs={"stop": stop, "ready": lambda s: box.setdefault("srv", s)},
        daemon=True)
    thread.start()
    try:
        for _ in range(300):
            if "srv" in box:
                break
            time.sleep(0.02)
        assert "srv" in box, "the server never came up"
        conn = UnixConn(short_sock)
        routes = ["/", "/?f=1", "/app.css", "/app.js", "/api/contract",
                  "/api/projects", "/nope", "/p/99"]
        for i in range(len(UGLY)):
            routes += ["/p/%d" % i, "/p/%d?f=1" % i, "/api/project?p=%d" % i,
                       "/api/log?p=%d" % i]
        offsets = {}
        for route in routes:
            conn.request("GET", route)
            resp = conn.getresponse()
            body = resp.read()
            assert resp.status in (200, 404), (route, resp.status)
            assert len(body) == int(resp.getheader("Content-Length"))
            if route.startswith("/api/log"):
                doc = json.loads(body.decode("utf-8"))
                offsets[route] = (doc.get("off"), doc.get("ident"))
        # and again from where the first read actually stopped
        for route, (off, ident) in offsets.items():
            conn.request("GET", "%s&off=%s&id=%s" % (route, off, ident or ""))
            resp = conn.getresponse()
            resp.read()
            assert resp.status == 200
        conn.request("GET", "/")            # a second index: the rescan path
        conn.getresponse().read()
        conn.close()
        # No chmod between the two snapshots: putting the mode back and
        # taking it away again moves the directory's own ctime, which is
        # exactly what this test is looking for.
        stop.set()
        thread.join(10)
        after = snapshot(root)
    finally:
        stop.set()
        thread.join(10)
        # Unconditional, including on a failure above: pytest cannot clean a
        # tmp tree with a mode-000 directory in it, and it then carries that
        # tree forward into every later session as `garbage-<uuid>`.
        os.chmod(made["unreadable"], 0o755)
    assert after == before, {
        k: (before.get(k), after.get(k))
        for k in set(before) | set(after) if before.get(k) != after.get(k)}
    assert not os.path.exists(short_sock)


def test_describe_emits_every_field_a_stage_dict_carries(ma, tmp_path):
    """A field added to STAGES must reach the console, or it is invisible.

    v0.4.0 added `cost` (1 seconds / 2 minutes / 3 hours, what the scheduler
    now sorts each round's ready set by) and `describe --json` went on emitting
    its hardcoded seven fields, so every stage came back `cost: None` and a
    front end could not have known the field existed. The projection is a list
    of names, so nothing failed - which is exactly why this compares the two
    sets rather than checking that the fields it knows about are present.
    """
    cfg = dict(ma.DEFAULT_CONFIG, results_dir=str(tmp_path / "r"))
    doc = ma.describe(cfg, ma.Paths(cfg), None)
    emitted = set(doc["stages"][0])
    # `out` and `inp` are lambdas; describe renders the first as `outputs` and
    # deliberately does not call the second, which needs a config it may not
    # have. `fn` is the stage function itself. Everything else is data and
    # belongs in the document.
    carried = set().union(*(set(st) for st in ma.STAGES)) - {"out", "inp", "fn"}
    missing = sorted(carried - emitted - {"outputs"})
    assert not missing, (
        f"STAGES carries {missing} and describe --json does not emit it, so a "
        f"console reading the contract cannot see it")


def test_a_parked_output_is_not_offered_to_the_console_as_work_in_progress(
        console, ma, tmp_path):
    """The naming rule behind `_park_superseded`, pinned against the reader it
    is a rule for.

    A superseded run's finished output is parked beside its target rather than
    renamed onto it. The console finds work in progress by matching
    `.<stem>.` in the declared output's own directory, and it consults that
    for any stage whose record says `running` - which is exactly the stage the
    REPLACEMENT is now running. A parked file named after the stem would
    therefore be offered to an operator as the live run's tool writing bytes
    right now, and, being older than the live temp, would eventually be
    reported as stalled against a run that is perfectly healthy. So the marker
    goes in FRONT of the stem, and this is what says the two halves still
    agree.
    """
    out = str(tmp_path / "hmm" / "pfam.tblout")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    open(out, "w", encoding="utf-8").close()
    state = str(tmp_path / ".metaannot_state.json")
    rec = ma.RunRecord(state, {}, ["metaannot", "run"], None, 999)
    ma.update_state(state, {}, (ma.RUN_KEY,), claim=rec.claim)
    ma._DECLARED_OUTPUTS.add(out)
    ma.save_state(state, {ma.RUN_KEY: {"run_id": "20260101T000000-9",
                                       "host": "elsewhere", "pid": 9,
                                       "started": "2026-01-01T00:00:00"}})
    ma._STATE_WATCH["seen"] = ma._STATE_WATCH["tried"] = 0.0
    with ma.atomic_out(out) as tmp:
        with open(tmp, "w", encoding="utf-8") as fh:
            fh.write("the superseded run's result\n")

    parked = [f for f in os.listdir(os.path.dirname(out))
              if f.startswith(ma.SUPERSEDED_SUFFIX)]
    assert parked, "nothing was parked, so there is nothing to check here"
    assert console.newest_part_file(out) is None, \
        "the console reads a parked output as the live run's work in progress"


# ----------------------------------------------------------------------
# an interpreter without the POSIX names
# ----------------------------------------------------------------------
#
# `console/console.py` could not be IMPORTED on Windows: a bare `import fcntl`
# at the top, and a class statement naming `socketserver.UnixStreamServer`,
# which the standard library defines only where `socket` has AF_UNIX. Linux CI
# could see neither, and macOS cannot either, so the import is tested here by
# taking the names away from a child interpreter and importing the console in
# it.
#
# WHAT THAT IS, AND WHAT IT IS NOT. It is this platform with some names
# removed. It shows that the module body runs without them, that the readers
# and renderers run without them, and that serving refuses by name before it
# creates anything. It is NOT Windows: os.path is still posixpath, files are
# still opened by a POSIX kernel, no CRT text mode exists to translate a byte,
# os.replace and file sharing behave as they do here, and stderr is not a
# cp1252 console. Which names Windows lacks is transcribed below from CPython's
# documentation - and, for socket.AF_UNIX and os.O_NOFOLLOW, which the
# documentation leaves conditional without mentioning Windows, from its source
# - and nobody here has measured it; a name filed under the wrong heading is a
# hole this cannot see. Only a run on Windows closes that.

# Every standard-library name the console's code dereferences - by attribute,
# by `from module import name`, or by a getattr() with a literal name and no
# default - by whether Windows has it. NEGATIVE SPACE: a name in neither set
# fails the test below, so a new `os.something` cannot arrive that way
# unclassified - and the names under WINDOWS_LACKS are exactly what the child
# interpreter is denied, so the list the simulation removes cannot fall behind
# the code it is simulating for.
WINDOWS_LACKS = frozenset("""
fcntl.LOCK_EX fcntl.LOCK_NB fcntl.flock
os.O_NOFOLLOW os.O_NONBLOCK os.getuid
signal.SIGHUP
socket.AF_UNIX
socketserver.UnixStreamServer
""".split())
WINDOWS_HAS = frozenset("""
argparse.ArgumentParser argparse.ArgumentTypeError
hashlib.sha256
html.escape
http.server.BaseHTTPRequestHandler
json.dumps json.loads
os.O_CREAT os.O_RDONLY os.O_RDWR os.SEEK_SET os.close os.environ os.fsencode
os.fstat os.lseek os.lstat os.mkdir os.open os.pardir os.read os.scandir
os.sep os.stat os.umask os.unlink
os.path.abspath os.path.basename os.path.dirname os.path.exists
os.path.expanduser os.path.isdir os.path.join os.path.realpath
os.path.relpath os.path.split os.path.splitext
re.compile re.fullmatch
signal.SIGINT signal.SIGTERM signal.SIG_IGN signal.getsignal signal.signal
socket.SOCK_STREAM socket.gethostname socket.socket socket.timeout
socketserver.ThreadingMixIn
stat.S_ISDIR stat.S_ISLNK stat.S_ISREG stat.S_ISSOCK stat.S_ISVTX
subprocess.PIPE subprocess.TimeoutExpired subprocess.run
sys.exc_info sys.executable sys.exit sys.stderr sys.stdout
threading.BoundedSemaphore threading.Event threading.Lock threading.Thread
time.localtime time.mktime time.monotonic time.sleep time.strftime
time.strptime time.time
urllib.parse.parse_qs urllib.parse.urlparse
""".split())
# The definitions that sit behind the gate: main() and serve() refuse before
# any of them runs, and ConsoleServer refuses in its own __init__. A list
# written by hand is only a claim, so the test below also fails if any of
# these is NAMED from a definition outside this set other than main() - which
# is what "behind the gate" has to mean for the list to be worth anything.
SERVING_SIDE = frozenset(("ConsoleServer", "banner", "runtime_dir", "serve",
                          "socket_path", "take_socket_name"))


def stdlib_names_by_site():
    """{dotted name: {where it is dereferenced}}.

    An attribute chain hanging off a name the console imports, cut to
    `module.attribute` (`os.path.attribute` for os.path), plus the names it
    takes with `from module import name`. "Where" is the top-level function
    or class whose BODY CODE reaches it at run time - or None for anything
    evaluated while the module is being imported, which is more than module
    scope: the bases of a class statement, a decorator, a default argument
    and the statements of a class body all run at import, and the second
    thing that broke the Windows import was exactly a base class.

    A `from module import name` is a dereference WHERE THE STATEMENT RUNS, and
    so is `getattr(module, "name")` with a literal and no default: the first
    version of this gave a from-import no site at all and did not see the
    getattr, so `from os import getuid` inside a reader, and
    `getattr(os, "getuid")()` in one, both passed.

    What this cannot see is a name reached some other way: through an alias,
    a getattr() with a computed string, or a getattr() with a literal AND a
    default - which is how console.py takes os.O_NONBLOCK, os.O_BINARY and
    socketserver.UnixStreamServer, on purpose, and why os.O_BINARY is in
    neither set below.
    """
    tree = ast.parse(source())
    mods, sites = set(), {}
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            mods |= {(a.asname or a.name).split(".")[0] for a in node.names}

    def visit(node, where, top):
        if isinstance(node, ast.ImportFrom):
            for a in node.names:
                sites.setdefault("%s.%s" % (node.module, a.name),
                                 set()).add(where)
        if (isinstance(node, ast.Call)
                and getattr(node.func, "id", None) == "getattr"
                and len(node.args) == 2
                and getattr(node.args[0], "id", None) in mods
                and isinstance(getattr(node.args[1], "value", None), str)):
            sites.setdefault("%s.%s" % (node.args[0].id, node.args[1].value),
                             set()).add(where)
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef,
                             ast.Lambda)):
            inner = top if where is None else where
            for field, value in ast.iter_fields(node):
                for child in (value if isinstance(value, list) else [value]):
                    if isinstance(child, ast.AST):
                        # the body runs when it is called; the rest - the
                        # decorators, the defaults - runs where the def does
                        visit(child, inner if field == "body" else where, top)
            return
        if isinstance(node, ast.Attribute):
            parts, cur = [], node
            while isinstance(cur, ast.Attribute):
                parts.append(cur.attr)
                cur = cur.value
            if isinstance(cur, ast.Name) and cur.id in mods:
                parts.reverse()
                deep = cur.id == "os" and parts[0] == "path" and len(parts) > 1
                sites.setdefault(
                    ".".join([cur.id] + parts[:2 if deep else 1]),
                    set()).add(where)
                return
        for child in ast.iter_child_nodes(node):
            visit(child, where, top)

    for top in tree.body:
        visit(top, None, getattr(top, "name", "module scope"))
    sites.pop("os.path", None)         # the parent of every os.path.<name>
    return sites


def serving_needs():
    """The console's own SERVING_NEEDS tuple, read as `module.name` strings."""
    for node in ast.parse(source()).body:
        if isinstance(node, ast.Assign) and any(
                getattr(t, "id", None) == "SERVING_NEEDS"
                for t in node.targets):
            return {"%s.%s" % (e.elts[0].value, e.elts[1].value)
                    for e in node.value.elts}
    raise AssertionError("console.py no longer declares SERVING_NEEDS")


def test_no_reader_and_no_import_touches_a_name_windows_does_not_have():
    """The audit that found the second import-time dependency, kept running.

    The report of the Windows failure named `import fcntl` and proposed
    guarding it. That would have moved the failure to the ConsoleServer class
    statement, which nobody had listed because nobody had a list. This is the
    list: every standard-library name the file dereferences is classified,
    the ones Windows lacks may be dereferenced only behind the serving gate,
    and the gate must ask about each of them.

    The classification itself is the part nothing here checks - see the block
    comment above.
    """
    sites = stdlib_names_by_site()
    unclassified = sorted(set(sites) - WINDOWS_HAS - WINDOWS_LACKS)
    assert not unclassified, (
        "console.py dereferences %s and nothing here says whether Windows "
        "has it. Look it up, file it under WINDOWS_HAS or WINDOWS_LACKS, and "
        "if Windows lacks it keep it behind the serving gate."
        % ", ".join(unclassified))
    stale = sorted((WINDOWS_HAS | WINDOWS_LACKS) - set(sites))
    assert not stale, (
        "these names are classified and console.py no longer dereferences "
        "them: %s" % ", ".join(stale))

    astray = sorted((name, where or "at import")
                    for name in WINDOWS_LACKS for where in sites[name]
                    if where not in SERVING_SIDE)
    assert not astray, (
        "a name Windows does not have is dereferenced at import, or outside "
        "the serving side where no gate stands in front of it: %s" % astray)

    # ...and the serving side is only "behind the gate" if nothing else calls
    # into it. Driven: `if not roots: runtime_dir()` added to discover(), a
    # reader, passed everything above.
    named = sorted(
        (node.id, getattr(top, "name", "module scope"))
        for top in ast.parse(source()).body for node in ast.walk(top)
        if isinstance(node, ast.Name) and node.id in SERVING_SIDE
        and getattr(top, "name", None) not in SERVING_SIDE | {"main"})
    assert not named, (
        "a serving-side definition is named outside the serving side, where "
        "no gate stands in front of it: %s" % named)

    asked = serving_needs()
    owed = {n for n in WINDOWS_LACKS if not n.startswith("fcntl.")}
    owed.add("fcntl.flock")            # the module is the thing that is absent
    assert asked == owed, (
        "why_not_servable() asks about %s; the serving side dereferences %s. "
        "A name it does not ask about is an AttributeError after the gate "
        "has let the caller through." % (sorted(asked), sorted(owed)))


# The child. It is written to a file and run, never imported here: it takes
# names out of the standard library of the process it runs in.
WINDOWS_SHAPE_PROBE = r"""
import importlib.util
import json
import os
import signal                                            # noqa: F401
import socket                                            # noqa: F401
import sys
import traceback

console_py, engine_py, work, lacks, absent = sys.argv[1:6]
lacks, absent = lacks.split(","), absent.split(",")

# subprocess FIRST. On this platform it needs POSIX names of its own, and it
# must not meet the shape half-imported.
import subprocess                                        # noqa: E402,F401

for dotted in lacks:
    mod, name = dotted.rsplit(".", 1)
    if mod in absent:
        sys.modules[mod] = None                          # importing it raises
    elif mod != "socketserver":
        __import__(mod)
        vars(sys.modules[mod]).pop(name, None)
# The standard library decides what socketserver is without AF_UNIX, not this
# script: forget the module and let its own hasattr() run again.
for name in ("socketserver", "http.server"):
    sys.modules.pop(name, None)
import socketserver                                      # noqa: E402,F401

took = {}
for dotted in lacks:
    mod, name = dotted.rsplit(".", 1)
    if mod in absent:
        try:
            __import__(mod)
            took[dotted] = False
        except ImportError:
            took[dotted] = True
    else:
        took[dotted] = not hasattr(sys.modules[mod], name)

# A platform that HAS O_BINARY, imitated on one that does not. The bit is
# recorded and taken back off before the real open sees it, because here that
# bit belongs to some other flag.
FAKE_BINARY = not hasattr(os, "O_BINARY")
if FAKE_BINARY:
    os.O_BINARY = 0x8000
opened = []
real_open = os.open


def recording_open(path, flags, *a, **k):
    opened.append([os.path.basename(str(path)), flags])
    return real_open(path, flags & ~0x8000 if FAKE_BINARY else flags, *a, **k)


os.open = recording_open
out = {"took": took, "o_binary": os.O_BINARY, "failed": {}}


def stage(name):
    # A raise is recorded under the stage's name and the next stage still
    # runs, so each test reads the failure that is its own.
    def run(fn):
        try:
            fn()
        except BaseException:                            # noqa: BLE001
            out["failed"][name] = traceback.format_exc()
    return run


def how_it_ends(fn):
    try:
        return "returned %r" % (fn(),)
    except con.Refuse as e:
        return "Refuse: %s" % e
    except Exception as e:                               # noqa: BLE001
        return "%s: %s" % (type(e).__name__, e)


spec = importlib.util.spec_from_file_location("console_under_shape", console_py)
con = importlib.util.module_from_spec(spec)
sys.modules["console_under_shape"] = con
results = os.path.join(work, "results")


@stage("import")
def _():
    spec.loader.exec_module(con)


@stage("readers")
def _():
    contract = con.Contract(con.run_describe(sys.executable, engine_py))
    os.makedirs(results)
    with open(os.path.join(results, contract.state_name), "w") as fh:
        json.dump({contract.run_key: {
            "run_id": "r", "version": contract.version, "host": "h",
            "pid": 4242, "started": "2026-01-01T00:00:00",
            "last_seen": "2026-01-01T00:00:30",
            "last_seen_epoch": 1767225630.0, "heartbeat_s": 30,
            "finished": None, "final_status": "running"}}, fh)
    with open(os.path.join(results, contract.lock_name), "w") as fh:
        json.dump({"pid": 4242, "host": "h",
                   "started": "2026-01-01T00:00:00"}, fh)
    with open(os.path.join(results, contract.log_name), "wb") as fh:
        fh.write(b"[    0.1s] INFO  first\n"
                 b"[    0.2s] WARN        pfam | second\n")
    del opened[:]
    project = con.Project(0, results, contract)
    view = con.project_view(project, sys.executable, engine_py)
    tail = con.tail_log(os.path.join(results, contract.log_name))
    page = con.render_project(view, contract)
    out.update(
        names=[contract.state_name, contract.lock_name, contract.log_name],
        opened=list(opened), stages=len(contract.stage_names),
        state_status=view["state_status"], rows=len(view["rows"]),
        lock_ps=con.lock_view(project).get("ps"),
        tail_ok=tail["ok"], tail_off=tail["off"], tail_size=tail["size"],
        log_lines=[r["text"] for r in con.parse_log(tail["text"])],
        page_has_table="<thead>" in page,
        page_has_traceback="Traceback" in page)


@stage("serving")
def _():
    forks = []
    describe = con.run_describe
    con.run_describe = lambda *a, **k: (forks.append(1), describe(*a, **k))[1]
    runtime = os.path.join(work, "runtime")
    os.environ["XDG_RUNTIME_DIR"] = runtime
    os.environ.pop("METAANNOT_CONSOLE_SOCK", None)
    said = []

    class Captured:
        def write(self, text):
            said.append(text)

        def flush(self):
            pass

    def run_main():
        real, sys.stderr = sys.stderr, Captured()
        try:
            # `results`, not `work`: the runtime directory this would make
            # is <work>/runtime, and with `work` itself watched the veto on
            # putting a socket inside a watched tree refused it first -
            # whatever the gate did.
            return con.main([results, "--metaannot", engine_py,
                             "--python", sys.executable])
        finally:
            sys.stderr = real

    sock = os.path.join(work, "s.sock")
    out.update(
        main=how_it_ends(run_main), main_stderr="".join(said),
        main_forked_the_engine=bool(forks),
        main_made_a_runtime_dir=os.path.exists(runtime),
        serve=how_it_ends(lambda: con.serve(None, sock)),
        serve_left=sorted(n for n in os.listdir(work)
                          if n.startswith("s.sock")),
        server=how_it_ends(
            lambda: con.ConsoleServer(sock, con.Handler, None)))


json.dump(out, sys.stdout)
"""


def shaped(tmp_path_factory, lacks):
    """What one child interpreter reported after being denied `lacks`,
    importing the console and using it."""
    work = tmp_path_factory.mktemp("shape")
    probe = work / "probe.py"
    probe.write_text(WINDOWS_SHAPE_PROBE, encoding="utf-8")
    (work / "w").mkdir()
    proc = subprocess.run(
        [sys.executable, str(probe), CONSOLE_PY, METAANNOT_PY,
         str(work / "w"), ",".join(sorted(lacks)),
         ",".join(ABSENT_SOMEWHERE)],
        capture_output=True, text=True, timeout=600, cwd=str(work))
    assert proc.returncode == 0, (
        "the probe itself died, which is a defect in the simulation and says "
        "nothing about the console:\n" + proc.stderr[-3000:])
    report = json.loads(proc.stdout)
    # A shape that did not take proves nothing, so it is checked before any
    # test believes it: each name really was gone when the console was
    # imported.
    assert set(report["took"]) == set(lacks) and all(
        report["took"].values()), report["took"]
    return report


@pytest.fixture(scope="module")
def windows_shaped(tmp_path_factory):
    """Every name in WINDOWS_LACKS denied."""
    return shaped(tmp_path_factory, WINDOWS_LACKS)


# ONE name denied, and the last one the serving side reaches. With every name
# gone, serving code that got past a missing gate would die on the FIRST of
# them - os.getuid in runtime_dir(), os.O_NOFOLLOW in take_socket_name() -
# before it had made anything, so "nothing was left behind" could not fail
# there whatever the gate did. With only this one gone it gets as far as the
# runtime directory and the lock file before it meets what is missing, and
# those two assertions are the ones that decide. Driven both ways.
ONE_NAME_SHORT = frozenset(("signal.SIGHUP",))


@pytest.fixture(scope="module")
def one_name_short(tmp_path_factory):
    return shaped(tmp_path_factory, ONE_NAME_SHORT)


def test_the_console_imports_where_fcntl_and_unix_sockets_do_not_exist(
        windows_shaped):
    """symptom: on Windows every test that asks for the console errored on
    `import fcntl`, and the one beside this that imports each module the
    console names failed on the same line. Guarding that import alone would
    have moved the failure to `class ConsoleServer(...,
    socketserver.UnixStreamServer)`.

    Proves: with every name in WINDOWS_LACKS taken away, the module body runs
    to the end. Does not prove it imports on Windows - see the block comment.
    """
    assert "import" not in windows_shaped["failed"], (
        "console.py does not import in an interpreter without the POSIX-only "
        "names:\n" + windows_shaped["failed"]["import"])


def test_the_readers_and_the_page_work_without_the_posix_only_names(
        windows_shaped):
    """symptom: a fix that stops at the import leaves `os.O_NONBLOCK` inside
    open_regular(), so the module imports and every reader raises
    AttributeError the first time it opens a file."""
    r = windows_shaped
    assert "import" not in r["failed"], "it did not import; see the test above"
    assert "readers" not in r["failed"], r["failed"]["readers"]
    assert r["state_status"] == "ok", r["state_status"]
    assert r["rows"] == r["stages"] and r["rows"] > 0
    assert r["tail_ok"] and r["tail_off"] == r["tail_size"] > 0
    assert len(r["log_lines"]) == 2 and r["log_lines"][1].endswith("second")
    assert r["lock_ps"] and "4242" in r["lock_ps"]
    assert r["page_has_table"] and not r["page_has_traceback"]


def test_every_read_open_asks_for_o_binary_wherever_the_platform_has_it(
        windows_shaped):
    """symptom, deduced and not observed: a bare os.open() on Windows is a CRT
    text-mode descriptor, so CRLF is translated and 0x1A ends the file under a
    log tail that resumes by byte offset. metaannot.py corrected the same
    omission in its own readers.

    Proves the flag is ASKED FOR on a platform that defines it. Nothing in
    this suite can reach a Windows CRT, so what the flag does there is not
    tested.
    """
    r = windows_shaped
    assert "readers" not in r["failed"] and "import" not in r["failed"], \
        r["failed"]
    seen = {name for name, _flags in r["opened"]}
    assert set(r["names"]) <= seen, (r["names"], sorted(seen))
    without = [(n, f) for n, f in r["opened"] if not f & r["o_binary"]]
    assert not without, (
        "these read opens did not ask for O_BINARY: %s" % without)


@pytest.mark.parametrize("shape", ["windows_shaped", "one_name_short"])
def test_serving_is_refused_by_name_before_anything_is_made_where_it_cannot_work(
        shape, request):
    """symptom: with the import fixed and no gate, `console.py DIR` on Windows
    forks the engine for its contract and then dies in socket_path() on
    `os.getuid` with a traceback - or, handed a uid, makes a runtime directory
    and only then finds it cannot use it. Refusing after creating is not
    refusing.

    In two shapes, because one cannot show both halves. Every name denied is
    the platform this is for, and there the refusal has to name them all. One
    name denied is where "before anything is made" is decided - see
    ONE_NAME_SHORT - and there the refusal has to name that one and no other.
    """
    r = request.getfixturevalue(shape)
    missing = serving_needs() & set(r["took"])
    assert missing, "this shape denies nothing the serving side asks about"
    assert "import" not in r["failed"], "it did not import; see the test above"
    assert "serving" not in r["failed"], r["failed"]["serving"]
    assert r["main"] == "returned 2", (r["main"], r["main_stderr"])
    assert r["main_stderr"].startswith("console: "), r["main_stderr"]
    for name in sorted(serving_needs()):
        assert (name + " - " in r["main_stderr"]) == (name in missing), (
            "the refusal %s %s:\n%s"
            % ("does not name" if name in missing else "names", name,
               r["main_stderr"]))
    assert not r["main_forked_the_engine"], \
        "main() ran describe before refusing a platform it cannot serve on"
    assert not r["main_made_a_runtime_dir"], \
        "main() created a runtime directory and then refused to use it"
    # ...and the same answer from the ways in that do not go through main(),
    # because "the way in is refused" is not the same as refused.
    assert r["serve"].startswith("Refuse: "), r["serve"]
    assert r["serve_left"] == [], \
        "serve() left %s behind before refusing" % r["serve_left"]
    assert r["server"].startswith("Refuse: "), r["server"]
