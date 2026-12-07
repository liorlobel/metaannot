# CLAUDE.md — metaannot on the lab server

Project context and standing rules. Read `TUTORIAL.md` for the runbook.

## What this is

`metaannot.py` is a single-file metaproteomics annotation pipeline. It takes
FragPipe, DIA-NN or MSstats **label-free** quantification — or FragPipe **TMT**
since v0.3.0 — plus a protein FASTA, annotates every protein with whatever
evidence exists for it, and bins proteins by that evidence so the fraction
KEGG-based analysis discards stops being invisible. It then writes an R
Markdown report and a QFeatures object.

One file. No package to install. `python metaannot.py --help`.

**FragPipe TMT is read, from the per-plex folders and nowhere else.** v0.3.0
added `quant_format: fragpipe_tmt`: `quant_table` becomes the FragPipe run
directory holding the `TMTn/` folders, and the reader takes the reporter
channels from each plex's `ion.tsv` or `peptide.tsv`, joins the plexes at
feature level, and carries the plex into the design as a covariate. Those
intensities are linear, so the log2 path, the roll-up and the
median-of-ratios size factor apply unchanged, and the `tmt:` block configures
the rest. Report the plex-exposure warning the join stage prints.

Every **other** TMT file is still refused by name, and that is a result rather
than a gap: the `tmt-report/` matrices are already log2, median-centred and
protein level; a per-plex `protein.tsv` would report one plex as the whole
experiment; and the TMT `msstats.csv` holds the channels in `Channel <mass>`
columns that no format here maps to samples. Every one of those refusals names
`quant_format: fragpipe_tmt` and the directory to point at instead. Apply what
it names; do not force the file through another format.

## Standing rules

1. **Run `doctor` before any long run, and read its output.** It checks tools,
   databases, the manifest-to-column mapping, and the CPU/RAM split. A missing
   database found by `doctor` costs a second; found at hour six it costs six
   hours.

2. **Install via `doctor --install-plan`, not `--fix`, unless Lior says
   otherwise.** The plan is a script to read before anything touches the
   filesystem. `--fix` downloads immediately; on a shared server with a
   Foldseek AFDB50 database (about 123 GB to download, ~200 GB on disk) that is
   not a decision to make on someone's behalf. `doctor` prints two totals — to
   download and on disk — before it does anything; report both either way, and
   say so if one looks off, since the per-item sizes it prints are
   hand-maintained.

3. **Never pass a bare `--force` without asking.** On its own it discards every
   cached stage, which on a real dataset is days of compute. Scoped, it is
   safe and supported: `--force` now discards the state records of exactly the
   stages selected by `--only`/`--from` and leaves every other stage's record
   intact, so `--force --only <stage>` redoes one stage and the rest still get
   a real signature check on the next run. Ask before the bare form; the scoped
   form is the normal way to redo something.

4. **One run per results directory.** A second run refuses with
   `another metaannot is already running here`. Do not pass `--force-unlock`
   to get past it — find out what the other process is first. The tool now
   holds you to that where it can prove it: if the lock names a pid on **this**
   host that the process table says is running, `--force-unlock` is refused
   and prints the pid, the host, when the run started, when it last stamped
   `_run`, the stages it has recorded running and the `ps -p` to run. Do that
   check. `--force-unlock-live` takes the directory anyway and is a claim you
   are making, not a retry — do not reach for it without asking. A lock from
   another node of the array is unprovable from here and is **not** refused:
   that is the case `--force-unlock` exists for.

   What a superseded run does to the replacement's **stage records** has the
   same three parts as its outputs below, and an earlier version of this rule
   called the whole of it "a guarantee with no clock in it", which it is not:

   - A **guarantee**: a state write names the keys it changes and writes
     **only** those. Into a readable document it merges them and writes every
     other record back unchanged; where the document is missing or unparseable
     it creates one holding just those keys. A run never rebuilds the rest of a
     document out of its own in-memory snapshot — three revisions kept that
     rebuild behind a guard and no guard works, because a replacement that has
     *finished* leaves a vacant lock and no `_run` to read, and a vacant lock
     cannot be told from a replacement that has not started. `--force`'s
     discard carries the record it was decided about, not just the stage name,
     so it deletes only what this run read at the start. And a run told by
     either ownership gate that it lost the directory writes nothing further at
     all: that latch is asked before anything is read, and nothing it observes
     afterwards gives the directory back.
   - A **clock**, and not the thirty-second one below: a record another process
     writes **between this run's pre-write read and its `os.replace`** is
     dropped rather than merged. That is a plain lost update and nothing
     detects it — the read-back after the write catches only a writer that
     lands *after* the rename. The window is one read-modify-rename, not a
     configurable interval, and it is the whole of what `update_state()` says
     it shrinks the loss to rather than eliminates. The mechanism is
     demonstrated by injecting a write into that gap; nobody has won that race
     at shipped speeds, so **treat the width as unmeasured, not as small**.
     `_judge_ownership` closes it for a *superseded* run only once that run has
     READ the replacement's `_run` — until then it is writing normally.
   - **Not covered at all**: the file itself, below.

   `_run` is not a record of work but the claim about **who owns the
   directory**, so it is written on positive proof and nothing else: a lock
   this run reads and finds is still its own, or one it could not read, which
   is no evidence that anything changed hands. On a **vacant** lock it is not
   written — and that is where a *guarantee* costs something rather than
   nothing. A vacancy is exactly what a replacement that took the directory and
   then exited leaves behind, and from inside a live run it is the same bytes
   as no replacement at all: nothing. So a run whose lock an operator, a
   tmp-reaper or a remount removed writes **no further `_run`** — no
   `last_seen`, no `final_status`, no `finished` — and a console reads it
   afterwards as a run that never ended. It goes on recording its stages. No
   ordinary run pays this: the lock comes off in an `atexit` hook that runs
   *after* the final stamp, and `kill` releases it and exits without stamping
   at all.

   The gate this replaced declined only the write that would **create** the
   document, and that gate was inoperative for every run that had recorded a
   stage — which is every real run. The stage record creates the document one
   call earlier, and `_run` then merged into the document the run had itself
   just made.

   What none of that protects is the file itself. If the state file is
   removed, or a remount or power loss leaves NULs in it, the records that
   were in it are gone, and the run says so once and carries on writing a
   document holding only what it writes from then on. **That costs a
   recomputation, not a wrong answer**: the outputs are still on disk and only
   their provenance is missing, and over-invalidating is the trade taken
   everywhere here. Do not restore that file from a copy while a run is using
   it, and do not delete it to "reset" anything (rule 5).

   **A write that cannot be MADE is not made, and is accounted for.** That is
   the other failure and it is nothing to do with concurrency: this run's own
   filesystem refusing the write — a full disk, an NFS `EIO` or `ESTALE`, a
   permissions flip, a Windows sharing violation. The read is opened twice
   before it is called unreadable and the write is retried through the merge
   loop; when the attempts run out the write is declined and neither half ever
   raises out of `update_state()`. **A stage that has already succeeded is
   never failed by this** (rule 1), which it was being, two ways: the `OSError`
   killed the run from the dispatch loop, and in the drain loop — where
   `finish()` runs inside a broad `except` — it reported the stage that had
   SUCCEEDED as the stage that failed. Nothing is held for a later write: a
   record written later would be written under a later answer about who owns
   the directory, which is the defect shape above. What is carried is the KEY
   NAME, in a ledger nothing reads to decide what to write, and the run names
   those records twice — when each is lost, and in an account before it exits
   that says whether the next run will recompute the stage or adopt its
   output. The log file is on the same filesystem, so it is part of the same
   failure: a line it will not take costs the line, said once, with stderr
   left raising. A `kill` gets no account at all, because the signal handler
   may not format a string or take a lock.

   Its **outputs** are a weaker claim, and an earlier version of this rule
   said flatly that such a run "does not rename its outputs over them", which
   is false for exactly the case the issue is about. What is true has three
   parts:

   - A **guarantee**: a stage that STARTS after the handover cannot rename,
     because `mark_running` is a merged write, so the succession check reads
     the document and refuses before the stage begins. This holds as long as
     the document was readable and its `_run` named the replacement.
   - A **clock**: a stage already running when the directory changed hands is
     only NOTICED, at whichever comes first of the next heartbeat tick and the
     fallback probe — `min(heartbeat_s, STATE_PROBE_S)`, thirty seconds as
     shipped. Inside that window nothing detects the handover, and the stage
     renames over the live run's output. A takeover that finishes in under a
     second is caught by nothing. Once it IS noticed, a declared output is
     parked as `.superseded.<stem>.<run_id>` and nothing is deleted.
   - **Not covered at all**: files a stage writes without going through
     `atomic_out` — `hhblits`' per-query `<id>.hhr`, `esmfold`'s `plddt.tsv`
     and `esmfold_failed.tsv`, and the `.done` sentinels of `diamond`,
     `hhblits` and `esmfold`. Those land in the live run's directory with no
     check and no warning.

   **Its TOOLS are a claim of their own, and this is the one that cost 98
   core-hours.** A `kill`, a `SIGHUP` and a Ctrl-C now take each tool's whole
   process GROUP down — so `interproscan.sh`'s java goes with it, which
   `proc.kill()` never reached — and the tools are killed before the lock is
   released, so the moment the directory is unlocked nothing of that run is
   still executing. What is NOT covered is every death that runs no handler:
   `SIGKILL`, the OOM reaper, a host reset. Those leave a live `hmmsearch`
   whose parent is gone, and the lock it was protected by is honestly
   reclaimable, because the pid in it really is dead. That is the gap the
   leftover census at the head of every run is for: it names the `.part` files
   that are lying there, and where one is GROWING it refuses the run rather
   than become the second writer. A refusal there is the tool holding you to
   this rule, not a bug — find the writer with `lsof`/`fuser` and stop it
   yourself. The one growing file it does NOT refuse is one minted by the live
   holder `--force-unlock-live` has just displaced, which is that flag's own
   case: it says so loudly and proceeds, because a second refusal on the
   evidence the flag was typed over would leave the flag with nothing to do. And note the trade the group kill makes: a tool is no longer in
   the terminal's foreground group, so it no longer dies with a closing tmux
   pane either (rule 6 is why that matters less than it sounds), and Ctrl-Z
   now suspends metaannot while its tools keep running.

   All of it is damage control after the fact, not permission: one writer per
   results directory is still the rule.

5. **Never delete anything under a results directory.** Stages are cached by
   signature, so deleting an output to "clean up" triggers a silent
   recomputation of that stage with no record of why. **Redo it instead:**
   `python metaannot.py run --config config.yaml --force --only <stage>`.
   `--only` alone reports the stage as cached and skips it, and `--force`
   scoped this way touches only the named stages, so every other stage keeps
   its signature and is still checked properly afterwards. The one thing that
   may be deleted by hand is scratch the run never records, and it is worth
   knowing which of it actually survives, because an earlier version of this
   rule said all of it did and that is not true:

   - `results/cluster/tmp`, `results/kofam/tmp` and `results/interpro/tmp`
     are handed to MMseqs2, KOfamScan and InterProScan as their `--tmp-dir`
     / `-T` and are **never removed**. These are the ones to delete by hand.
   - `results/foldseek/tmp*` is removed by the run itself, in a `finally`, as
     each target search returns — so a non-zero exit cleans up and only a
     `kill` leaves one behind. `results/foldseek/tmpc` is removed on the
     success path only, so it leaks on a non-zero exit as well as on a kill.

   The hundreds of GB belong to the Foldseek trees at their PEAK, during the
   stage, not to what is left afterwards: scratch peaks at one target's tree
   rather than the sum over targets. Budget the space; do not expect to
   reclaim it by deleting afterwards, because on an ordinary run there is
   nothing left to delete.

   A dot-prefixed `.part` leftover is **not** in that carve-out, and the
   program will never remove one: it is the part-written (sometimes the
   complete) output of real work, it is the only artefact that shows a tool
   ran twice, and while an orphaned writer still holds the inode an `unlink`
   would not even free the space — it would only hide the bytes from `du` and
   destroy `lsof <path>`, which is the one handle that gets from the file back
   to the process. `find results -name '.*.part.*'` lists them and every run
   says what it found; removing one is a human's `rm`, deliberately.

6. **Long runs go in tmux.** An SSH drop mid-run leaves partial state. It
   resumes correctly, but only if the process was allowed to record what it
   finished.

7. **Check ID overlap before committing to a run.** The single most common
   failure is protein identifiers in the FASTA not matching those in the
   eggNOG table or the quant file. metaannot aborts below 50% overlap and
   names the transform that fixes it; where the mismatch is a prefix the
   search database added (`uhgpSM_`, `HUMANHOST_`) it names the prefix to put
   in `emapper_strip_id_prefix` instead. Apply what it names. Do not raise
   `emapper_min_coverage` to get past it.

8. **Seventeen of the twenty-one stages have been run on real data. Four
   have not.** One label-free dataset went end to end — FragPipe
   `combined_peptide.tsv` + manifest + precomputed eggNOG, 38,204 proteins —
   through `emapper`, `pfam`, `dbcan`, `diamond`, `cluster`, `ncbifam`,
   `kofam`, `interpro`, `signalp`, `tmbed`, `esmfold`, `foldseek`,
   `integrate`, `finalise` and `join`, and both the report and the R object
   were built from it. The 8-plex FragPipe TMT run has since finished too —
   455,571 proteins in 84.2 h — and it added `unipept` (195 s) and
   `taxonomy` (27 s) to the list above. What has still never run on real data
   is `smorf`, `context`, `hhblits` and `jackhmmer` — all off by default —
   so a run that enables one of those is validation rather than production:
   sanity-check its counts against the expectations in `TUTORIAL.md` and say
   plainly when something looks wrong. `3p_profile_only` is fed only by
   `hhblits` and `jackhmmer`, so no run has ever put a protein in it.

   **The TMT run ran under the old global `diamond_min_pident: 30`, and it
   has been re-derived under the current floors.** `run --from integrate`
   takes 3 min 49 s and settles it: the CARD column goes 15,374 – 4,128
   proteins and VFDB 68,103 – 19,169, while the BINS move by four proteins
   in total (`3_annotated_no_ko` –4, `4_dark` +4) and `source_agreement.tsv`
   comes back byte-identical. **Quote the dark-matter figures from either
   run; quote CARD and VFDB only from a re-derived one.** That run also
   predates `source_sha256`, so its build is named only by a version string
   four distinct builds on that machine shared — which is the other reason
   the re-derivation, not the original, is the citable artefact.

9. **A `parsed 0 ... from a non-empty file` warning is not noise.** It means a
   tool's output is truncated or in an unexpected format, so every protein
   silently loses that evidence and the bins shift. Stop and investigate.

10. **Report numbers, do not summarise them away.** If 71% of proteins land in
   the KO-less bins, say 71%. If a stage warns, surface the warning.

11. **To watch a run, use the console; do not write something that touches the
   results directory.** `python3 console/console.py --root <dir>` on the
   machine doing the run serves one read-only page over a mode-0700 UNIX
   socket, reached with `ssh -N -L 8080:<socket> <host>` and a browser. It is
   safe to point at a job that is already running precisely because it writes
   nothing anywhere near it. `tail -f results/metaannot.log` and reading
   `.metaannot_state.json` are fine too. Writing into a results directory in
   order to monitor one is not — see rule 4: one writer per results directory,
   and a watcher that writes is a second writer.

## Where things live

| | |
|---|---|
| tool | `metaannot.py` (this directory) |
| console | `console/console.py` — a read-only watcher, its own program |
| config | `config.yaml` |
| databases | the large storage array, **not** the OS disk |
| results | one directory per project, on the large array |
| inputs | FragPipe output directory + `.fp-manifest` |

## Machines

- **Server (Fedora)**: everything CPU — hmmsearch, DIAMOND, MMseqs2, Foldseek,
  InterProScan, the roll-up, the join.
- **RTX laptop**: the two GPU stages only, `tmbed` and `esmfold`. Results are
  rsynced back and metaannot *adopts* them rather than recomputing.
- **MacBook (R stack)**: the report and the R object, if R is not on the server.

## Things that are deliberate, do not "fix" them

- Global KEGG maps (01100, 01110, …) are excluded from the pathway test.
- `-dp` on InterProScan disables the precalculated lookup, which only holds
  UniParc matches and is useless for novel metagenome ORFs.
- Foldseek searches its targets serially. Two 100 GB+ indices at once thrash.
- **The dispatch order is two numbers per stage and only their ORDER is a
  claim.** `cost` (3 hours / 2 minutes / 1 seconds) is the rank, and it is
  also the ratio `share()` divides the machine by, which is why it stays
  coarse. `order_s` is what that stage took on the 38,204-protein reference
  run whose table is in README's Scale section, and it exists only to break
  the ties in the rank: eleven stages are hours-class, they tied on the
  ordinal, and a stable sort therefore dispatched InterProScan — the longest
  stage on that run, though not on the 455,571-protein one, where SignalP and
  TMbed each ran a little longer — seventh of its own rank until the tie-break
  was added. Three things not to "fix". Do not normalise, average or fit those
  seconds, and do not replace them with a constant per rank: list scheduling
  reads only their order, so any monotone rescaling schedules identically and
  a constant is the ordinal again. Do not hand the dispatch key to `share()`
  or to the starvation WARN — a rank is a ratio of a machine and seconds are
  only an order, which is what `stage_cost()` exists for. And do not make the
  scheduler read `seconds` out of `.metaannot_state.json` without reading the
  long comment at `STAGE_ORDER_S` first: a recorded duration exists only where
  that stage already ran in that directory, so it is worth nothing on a first
  run — which is every cohort directory in `examples/server-run-plan` — and
  `seconds` is partly a product of the CPU cut `share()` gave the stage, so
  feeding it back makes the scheduler's past decision its present input.
- `MANUAL` items in `doctor` are not oversights; they are licence-gated or
  version-specific and must not be automated.
- The taxon reference is a median of ratios, not a sum. A sum is biased by any
  strongly changing member of the taxon.
- Isobaric input reached through the **wrong** `quant_format` is refused, not
  read. Returning the pooled MS1 column as the sole "sample", or a
  `tmt-report/` matrix as though its values were linear, was silently wrong; a
  loud death that names `quant_format: fragpipe_tmt` is the intended
  behaviour. Do not weaken a refusal to get a TMT run through — point the
  supported reader at the run directory instead.
- A FragPipe intensity of `0` means "not quantified", not "measured as zero",
  so it is read as missing (`zero_intensity_is_missing: true`, and the run
  logs how many cells that was). Summing zeros as real values turns
  missingness into fold change. Set it false only to reproduce someone else's
  numbers.
- A **FIFO** at an input works where the run reads that input **once**, and is
  refused immediately where it reads it more than once. That is the design, and
  the boundary is measured rather than assumed: a pipe can be drained once, so
  `mkfifo p; zcat big.faa.gz > p &` really does feed this tool from a disk with
  no room on it — at `quant_table`, at `manifest` and at each
  `emapper_precomputed` entry, which a default run opens once each — and cannot
  work at `proteins_faa`, which it opens three times. The counts come from
  `INPUT_READ_SITES` and are computed for the config in hand, so the answer
  changes with the config; `doctor` prints them. **Do not quote the default
  list at somebody**: with `run.taxonomy` on the manifest is read twice and a
  pipe there is refused, and the database paths are in the plan too —
  `unipept.result` once, and each `.dmp` under `db.ncbi_taxonomy` once per
  stage that builds a taxonomy, which is two when `run.taxonomy` and
  `taxon_rank` are both set. On `quant_format: fragpipe_tmt` the plan counts
  the files inside the run directory — each plex's level file, its annotation,
  its `psm.tsv` where `tmt.min_purity` reads one — because `quant_table` names
  a directory there and a directory is not what gets opened. One read in the
  plan is CONDITIONAL and marked: `peptide_features()` re-reads the quant
  table with the peptide-only reader when the full one refuses it, which turns
  on the table and not on the config, so the plan counts it (a pipe cannot be
  promised) and a measurement of a completed run is not held to it. Read the
  row. Where a pipe is allowed, `run`
  opens it non-blocking, says on the log that it is waiting, and waits
  `fifo_wait_s` (6 hours) **for each next byte** before dying with the path in
  the message and with whether anything was holding the write end. A stream
  that ends early is an error, not a short file. `doctor` never waits at all
  and refuses a FIFO on the row, because a command whose job is to answer
  before the run is worthless if it can block. Do not "fix" any of it: a `run`
  that refused every pipe would remove a working workflow, a `run` that waited
  at a multi-read input would sell six hours for a failure it could have
  reported in the first second, and a `doctor` that waited would remove the
  only thing that can tell you about the pipe first.
- **The report's coverage gate is silent on a bin that quantified nothing.**
  A bin at 0/0 lost nothing at that step, and `3p_profile_only` is 0/0 on every
  run there has ever been (rule 8), so a GATE firing on it each time is exactly
  the noise that teaches a reader to skip the line the report most needs them
  to read. Under `COVERAGE_MIN_N` quantified groups the same zero is a NOTE
  instead of a GATE. Do not "complete" the rule by gating every bin, and do not
  add a per-bin percentage floor: the percentage is computed over the KO-less
  bins TOGETHER on purpose, because that is the population the claim is about,
  and a floor per bin would either fire on every sparse rare bin or never fire.
  Neither `min_valid_per_group` nor `min_features_per_protein` is changed by
  any of it — the point is that the consequence of the choice is impossible to
  miss, not that the choice is prevented. The floor applies wherever the rule
  is repeated, the ratio model included: a GATE that fires on a document with
  nothing wrong with it spends the attention the loud line needs. And the
  denominator a coverage fraction is set against is the WHOLE model —
  `sum(cov_tab$n_tested)`, unbinned groups included, because they are fitted —
  while every per-bin number rightly drops them; getting that backwards makes
  coverage look better than it is in the report's loudest sentence.
- A repeated sample name in an `.fp-manifest` is a **fraction**, not a
  duplicate. Fraction rows are collapsed to one sample; the manifest is only
  refused when the rows genuinely disagree about the design.
- **Every tool is launched in a session of its own**
  (`start_new_session=True`), through one helper, with `stdin` on
  `/dev/null`. It is not tidiness: a process group is the only handle that
  reaches a launcher's children, and `proc.kill()` left them alive with
  `ppid 1` and still inside metaannot's OWN group, where no group kill could
  reach them without suicide. Do not route a long-lived child around that
  helper; the four probes that skip it are named in an allowlist a test
  holds, and a test derives this number from that allowlist rather than
  trusting the sentence. And do not add an `os.kill(pid)` beside the `killpg` as belt
  and braces: a stale pgid usually names no group at all, while a stale pid
  names whatever now holds it, so that backstop would be the one call able to
  reach a stranger.
- **The leftover census reports and refuses; it never kills and never
  deletes.** The pid in a `.part` name is metaannot's, not the tool's, it
  carries no host, and it can have been recycled — so there is no point at
  which "this is mine to kill" can be asserted about an orphan, and the
  program hands the operator `lsof`/`ps -p` instead. Do not add a reaper that
  resolves the writer from `/proc/*/fd` and kills it: an inode proves a
  process is *a* writer, not that it is *our tool*, and one wrongly killed
  30-hour stage costs more than the core-hours it would save.
- **It refuses on one piece of evidence and has exactly one exemption.** The
  evidence is a `.part` file whose SIZE changed over the two-second watch. The
  exemption is a file whose MINTING pid is the holder `--force-unlock-live`
  has just taken the directory from, where this host proved that holder alive
  before the lock changed hands: a live holder's tool is precisely what leaves
  a file growing, so refusing there refused that flag's only case and made a
  documented flag inert. The exemption is per FILE and keyed on what the lock
  actually DISPLACED, never on the flag — a `--force-unlock-live` over a
  corpse, a vacancy, a garbled file or another node's lock displaced no live
  run and excuses nothing. Do not widen it to the flag: that flag is an
  assertion about one process, and the writer the census is for is the one
  nobody has heard of.
- The console's three refusals are the design, not gaps to fill. It writes
  nothing into a results directory; it does not import metaannot, taking
  everything it knows from `metaannot.py describe --json`; and it never asserts
  that a run is dead, because a stopped heartbeat is not a stopped process and
  the engine's rule is that unprovable means alive. So there is no `do_POST`,
  no `--force-unlock` button and no death verdict to add. `CONSOLE_VERSION` is
  its own number and does not track `__version__`.
