# Helmholtz FMM roadmap

The tasks of `docs/design/helmholtz-fmm-proposal.md` (draft 0.8), Section 10, in the order
`/next-task` takes them. The proposal is the full record: each task's *Done when* condenses
its acceptance criterion in the §10 table, and where the two differ the proposal wins.
Progress is logged in `docs/helmholtz/progress.md`; each task's plan is
`docs/helmholtz/tasks/<ID>.md`; each milestone's gate report is
`docs/helmholtz/gates/<milestone>.md`.

Status (2026-12-16, the plan to H9.G): **HR, H0, H1, H2, H3, H4, H5, H6 and H8 closed** (HR, H0 and H8 in one gate run,
2026-12-14: `docs/helmholtz/gates/HR.md`, `gates/H0.md`, `gates/H8.md`, review `docs/reviews/2026-12-14-H8.md`;
`gates/H1.md`, 2026-11-19; `gates/H2.md`, 2026-12-04; `gates/H3.md`, 2026-11-02; `gates/H4.md`, 2026-11-25; `gates/H5.md`,
2026-12-08; `gates/H6.md`, 2026-11-12). H7 and H9 are open and run in three lanes, to close by 2026-12-18 ("The plan to
H9.G" below; the user, 2026-12-12: "All decisions as recommended, apart from the M6 timed run"). Kathleen lane (item 21):
its list done: CH9.1b (CH9.1's Kathleen campaign: 20 rows on one node, ours at four splits, 4 × 10 the node's split under
`Assigned`, 9 cases above 1.1× for CH9.1c2) and CHA.20 (`check.sbatch`'s tests at CI's opt-level 1, `root strict` in
38.5 min); off the list, CH8.7 by name (the cut stays off and the 4 GiB cap stays under `Assigned`, 40 × 1 the faster
split at four nodes, the rule on the plan in hand), CH8.8 by name (the multipole exchange holds one level's buffers,
`MultipoleBuffers::Shared` the Helmholtz default: −1.4 to −2.2 GB of a node's peak on W1 kD = 1000) and CH8.9 by name (under
`Shared` the top's byte cap 1 GiB per node again: the node's peak 1.2–2.8 GB lower in every case, −1.1 % time, bit for
bit), and CH8.5 by name (the waves' tables, buffer and scratch only on the levels with V pairs: on W1 at 10⁻⁸ the
leaf level's 0.6 GB of tables a node gone, its 8.6 GB buffer never resident, bit for bit) and CH8.3 by name (no
translation tables or calls above the first far level, the coarsest a V, W or X pair reads: on W1 at kD = 1000 level 1's
151 MB a node and 0.9 s of M2M and L2L gone, bit for bit); it waits for H7.G and H9.G. locust lane (item 22): CH7.5f,
CH0.5, CH7.2, CH7.3, CH7.1 (CH7.1a–c), CH7.4 (CH7.4a, CH7.4b), CH7.5d, CH7.5e and CH7.6 (H7's campaign: the host 0.33 of
FMM3D's time, the device 1.87) done; next H7.G. Mac lane (item 23): CH9.0a, CH0.8b, CH9.0b,
CH9.1a (CH9.1a1) and CH9.1c1 done (and, off the list, CH9.0c1, CH9.0c2a and CH9.0c2b, the dipoles' P2P and prices);
next CH9.1c2 (waits H7.G), H9.G. No timed run on the M6. CHR.3 and CH8.1c closed unrun (into
CH4.6b and CH8.2); D10 signed off (the transform as a GEMM); the Helmholtz device path f64 only at H7's close (D3; CH7.7
off the list). Off the list: eight H4 tasks, CH4.6b, CH4.9c, CH6.1i, CH2.3e, CH2.3g, CH2.3h, CH2.1d3d, CH2.1d3c3,
CHA.7d4, CHA.7d5, CH8.4, CH8.6c (CH8.3, CH8.5, CH8.7, CH8.8 and CH8.9 done), CH9.0c, CH9.1a2 and
CH9.1d (which holds the earlier reviews' Alsos for CH9.1: the gate's risk 1, kept off by the user, 2026-12-14). The
project was renamed tetraleaf on 2026-11-21. Of H7, CH7.1, CH7.2, CH7.3, CH7.4, CH7.5a–f and CH7.6 are done, and of H9, CH9.0a,
CH9.0b, CH9.1a1, CH9.1b and CH9.1c1. The history of this line until H6.G is in
`progress.md` and in this file's history (`git show 4b5b37f:docs/helmholtz/roadmap.md`); until H1.G
in `git show 8475009:docs/helmholtz/roadmap.md`; until the H4 gate in `git show
4d28d41:docs/helmholtz/roadmap.md`; until its second run in `git show 03bc2bd:docs/helmholtz/roadmap.md`;
until CHA.10a in `git show 6bad3c2:docs/helmholtz/roadmap.md`; until CH0.9 in `git show
dc69cd4:docs/helmholtz/roadmap.md`; until CH4.6a1 in `git show 34e3caf:docs/helmholtz/roadmap.md`;
until CH4.6a2 in `git show 7c8177d:docs/helmholtz/roadmap.md`; until CH4.9a1 in `git show
9758028:docs/helmholtz/roadmap.md`; until CH4.9a2a in `git show a62c5b9:docs/helmholtz/roadmap.md`;
until CH4.9a2b in `git show 9401720:docs/helmholtz/roadmap.md`; until CH4.9b1 in `git show
c2ccf51:docs/helmholtz/roadmap.md`; until CH4.9b2 in `git show 2a65aa1:docs/helmholtz/roadmap.md`;
until CH2.1a in `git show 72bcf40:docs/helmholtz/roadmap.md`; until CH2.1b in `git show
2413c5b:docs/helmholtz/roadmap.md`; until CH2.1c in `git show b8d37fc:docs/helmholtz/roadmap.md`; until CH2.1e in `git show
4f8027d:docs/helmholtz/roadmap.md`; until CH2.2a in `git show 49208e4:docs/helmholtz/roadmap.md`; until CH2.2b1 in `git show 63a7a4f:docs/helmholtz/roadmap.md`; until CH2.2b2 in `git show f47d676:docs/helmholtz/roadmap.md`; until CH2.2b3a in `git show 98ca266:docs/helmholtz/roadmap.md`; until CH2.2b3b in `git show 40814db:docs/helmholtz/roadmap.md`; until CH2.2c in `git show 394d928:docs/helmholtz/roadmap.md`; until CH2.3a in `git show 147fb28:docs/helmholtz/roadmap.md`; until CH2.3b in `git show 2f38ccf:docs/helmholtz/roadmap.md`; until CH2.1d2 in `git show db87412:docs/helmholtz/roadmap.md`; until CH2.1d3b in `git show 2d79dff:docs/helmholtz/roadmap.md`; until CH2.1d3c1 in `git show 81bd0c6:docs/helmholtz/roadmap.md`; until CH2.1d3c2 in `git show 78368d2:docs/helmholtz/roadmap.md`; until CH2.5 in `git show 3991d9d5:docs/helmholtz/roadmap.md`; until H2.G in `git show 719be362:docs/helmholtz/roadmap.md`; until CHA.9a1 in `git show 31163a28:docs/helmholtz/roadmap.md`; until CHA.9a2 in `git show 340c8665:docs/helmholtz/roadmap.md`; until CHA.9a3 in `git show c5331c30:docs/helmholtz/roadmap.md`; until CHA.8a in `git show f36be06c:docs/helmholtz/roadmap.md`; until CH2.3f1 in `git show 7b0c8156:docs/helmholtz/roadmap.md`; until CH5.1a in `git show 6fa469bf:docs/helmholtz/roadmap.md`; until CH5.1c1 in `git show 49ca355b:docs/helmholtz/roadmap.md`; until CH5.1c2 in `git show 1b4208ab:docs/helmholtz/roadmap.md`; until CH5.3 in `git show c4b8e7d2:docs/helmholtz/roadmap.md`; until the H5 gate in `git show 4c1d3422:docs/helmholtz/roadmap.md`; until CH5.4b2 in `git show 989f3bb1:docs/helmholtz/roadmap.md`; until the H5 gate's second run in `git show 3b4a1554:docs/helmholtz/roadmap.md`; until CHA.15 in `git show 6b26aff1:docs/helmholtz/roadmap.md`; until CHA.7a1 in `git show a158ea44:docs/helmholtz/roadmap.md`; until CHA.7a2 in `git show 5374aed2:docs/helmholtz/roadmap.md`; until CH8.0a in `git show 993fe2de:docs/helmholtz/roadmap.md`; until CH8.0b in `git show 0b4882f4:docs/helmholtz/roadmap.md`; until CH8.0c1 in `git show 65f8401e:docs/helmholtz/roadmap.md`; until CH8.0c2a in `git show 230d1943:docs/helmholtz/roadmap.md`; until CH8.0c2b in `git show 6c6dea2a:docs/helmholtz/roadmap.md`; until CH8.0c3 in `git show eeabc0d1:docs/helmholtz/roadmap.md`; until CHA.7b in `git show d7490c72:docs/helmholtz/roadmap.md`; until CH8.0d in `git show 8d80aa89:docs/helmholtz/roadmap.md`; until CHA.7c in `git show 1b8a7aac:docs/helmholtz/roadmap.md`; until CHA.7d1 in `git show 79aac917:docs/helmholtz/roadmap.md`; until CHA.7d2 in `git show dec4a6a7:docs/helmholtz/roadmap.md`; until CHA.7d3 in `git show 1bb73c10:docs/helmholtz/roadmap.md`; until CHA.7e1 in `git show 37f6bcda:docs/helmholtz/roadmap.md`; until the plan of 2026-12-12 in `git show 3ec30253:docs/helmholtz/roadmap.md`; until the HR, H0 and H8 gate in `git show 28debd14:docs/helmholtz/roadmap.md`.

## How `/next-task` reads this file

- `- [ ]` is open, `- [x]` done. The tick is part of the task's own pull request, so a task
  counts as done once that PR is merged into `main`.
- Work in flight is not marked here. A task with a branch `tbetcke/h-<id>` or an open PR is
  in progress: a **draft** PR waits for machine runs, a sign-off or an open question (its
  plan file says which); a **ready** PR waits for the user's merge.
- A task is **runnable** when it is open, has no branch or open PR, and everything in its
  *Needs* is done: the tasks ticked on `main`, the decisions signed off in the table below.
  Every task also needs **D0**.
- `/next-task` takes the first runnable task of the **priority list** below, in its order.
  If the first open task of the list waits only for decisions, it asks the user for them
  first. If no task of the list is runnable (the rest wait for a merge, a machine run or a
  sign-off), it says what the list waits for and stops; it takes a task off the list only
  when the user names one. With the list empty or all ticked, it takes the first runnable
  task in the order of this file, as before.
- From 2026-12-12 the list runs in three lanes ("The plan to H9.G" below), each a session on the
  development Mac. A session is started with a task of its lane by name (`/next-task CH7.2`) and
  takes that lane's tasks only; without a name `/next-task` says which task each lane has next and
  asks. No timed run goes to the M6 (the plan's decision 3).
- A task too big for one reviewable PR is split here into lettered sub-tasks (CH3.1a,
  CH3.1b), each with its own *Done when* and *Needs*, before it starts.
- Each milestone is mirrored as a GitHub issue (labels `enhancement`, `helmholtz`), ticked
  and closed from this file on every push to `main` (tools/roadmap/README.md). Change this
  file, never the issues; a task's PR ends with `Part of #<n>`, its milestone's issue.
- *Machines* names the machines its runs need besides the development Mac (the M6 since
  2026-10-31, the M3 Max before). *Sign-off* marks a task whose PR ends with questions for
  the user; the tasks that need it wait for the answer.
- "Review <date>, <finding>" cites a finding of a project review in `docs/reviews/`
  (`docs/reviews/2026-11-12-H6.md`: M5, A2, L1, …). The architecture tasks that come out of a
  review are the section "HA" at the end of this file, with IDs CHA.<n>; it is not a
  milestone, has no gate and no issue, so a CHA task's PR has no `Part of` line.

## The plan to H9.G: three lanes (2026-12-12)

Signed off by the user on 2026-12-12 ("The proposal looks good. All decisions as recommended, apart from the M6 timed run. All timed runs should be outside the M6"),
on a review of the open tasks that the user asked for that day, to close every milestone by Friday
2026-12-18: 22 open lines blocked a gate, and the serial loop at about four tasks a day does not reach
it (H5's three planned tasks took twelve PRs, #303–#314). Every session runs on the development Mac
and drives Kathleen and locust through `tools/` (the user: "I can only run it on the Mac").
Twelve decisions:

1. **Three lanes**, each one session started with `/next-task <ID>`; within a lane the tasks stay
   serial, one branch and one PR each.
   - *Kathleen lane* (H8, then CH9.1 on the host): CH8.1b, CH8.1d, CH8.2, the gate run of HR, H0 and
     H8, CH9.1b.
   - *locust lane* (H7, the critical path): CH7.5f, CH0.5, CH7.2, CH7.3, CH7.1, CH7.4, CH7.5d,
     CH7.5e, CH7.6, H7.G.
   - *Mac lane* (H9 and H0's census): CH9.0a, CH0.8b, CH9.0b, CH9.1a, CH9.1c, H9.G.
2. **Lane rules** (`.claude/skills/next-task/SKILL.md`, "Lanes"): a session syncs its own lane's PRs
   only; one worktree per lane with its own target directory; the Kathleen lane alone rewrites the
   Status paragraph; the heavy checks run on the lane's machine.
3. **No timed run on the M6** (the user's change to the recommendation: "All timed runs should be outside the M6"): D9 and every timing
   on locust and Kathleen; CH9.1 without its M6 node; CH7.5f and CH7.5e without Metal's times.
   Correctness tests on the M6 stay, Metal's included.
4. **Merging without a question each time**: a PR that ends with no question and no pending run is
   merged by its session once every CI job is green; a PR with questions waits for the answer.
5. **HR**: CHR.3 leaves HR.G under D7 and is CH4.6b's.
6. **D10**: the device transform as a GEMM; CH0.5 a bounded measurement.
7. **D3 on the device**: f64 only at H7's close; f32 and Metal refused at build; CH7.7 the follow-up.
8. **H7.G's *Needs***: CH7.5e, then CH7.5d, leave them if not merged by the night of Wednesday
   2026-12-16.
9. **CH9.1**: split into CH9.1a–c, the matrix in tiers within about 12 hours per machine; CH7.6 is its
   locust part. Amended 2026-12-13 at CH9.1a1 (the user on #344, 2026-12-13, given in the Kathleen lane and relayed by it: Q1 "Yes", Q2 "Yes", Q3 "the two-hour budget (Kathleen lane's proposal)"): at most two hours per machine, ε at T3, ours at
   one split, FMM3D's timed launches at REPEAT 1 (A and B kept); 20 rows on Kathleen (1.75 h), 16 on locust (1.64 h);
   the rest of the matrix CH9.1d, off the list.
10. **Gates**: one run of `/milestone-gate` for HR, H0 and H8; H9.G on H7.G's two review passes.
11. **Timings**: one campaign per milestone (CH8.2, CH7.6); the tasks before them prove correctness,
    bits and memory. D9 stays in the task that changes Laplace's code (CH8.1d, CH7.5f).
12. **Planning**: one pass writes the plans of the lanes' tasks and asks their questions in one batch;
    a default gets its decision rule before its runs.

Three changes of the proposal that no numbered decision names, taken with it ("The proposal looks
good"): CH8.1c closed into CH8.2; the Helmholtz device operator's skeleton, with the host fallback per
level and kind, in CH7.2's PR; one CONVENTIONS change for the dipole convention and §3.15 "Precision
and range" (CH9.0a).

## Priority list: the path to H4, then H2, H5, H8 and H7

Set by the user on 2026-11-12 at the H6 gate ("As proposed (Recommended)";
`docs/helmholtz/gates/H6.md` §5 and question 4), D6's order: with the low-frequency M2L done,
the far field at kD = 500 is mostly the high-frequency levels' RCR. It replaces the list of
2026-11-02, the path to H6, which finished with CH6.1h and H6.G. H4's follow-ups first, then
the signatures' convention and trusted path, then H4's tasks, then the FFTW track (corrected at
the H4 gate: CH4.6 needs H4, H4.G does not need CH4.6; `gates/H4.md` §4, R1). Amended on 2026-11-12 by the triage of the review after the H6 gate
(`docs/reviews/2026-11-12-H6.md` §3; questions 1 and 3 of #209, the user, 2026-11-12, on #209: "I agree", to the
recommendations): CH4.0e and CHA.1 to CHA.3 before CH1.3d. Amended on 2026-11-16 by CH4.0e's
sign-off (#220's question 1, the user: "Both questions as recommended."): H4 goes ahead, for kD
beyond D1 and the high-frequency classes CH4.3 calibrates, after CH4.0h and CH4.0i; the reason
for H4 above is replaced by CH4.0e's report §3 (inside D1 the high-frequency RCR levels are
14–31 % of build plus one evaluation, on W1 at kD = 500 alone). Amended on 2026-11-16 by
CH4.0h's sign-off (#221's question 2, the user: "Please sign off questions as recommended."): CH4.0j beside CH4.0i in
item 6, CH4.0k off the list. Amended on 2026-11-19 at the H1 gate (`docs/helmholtz/gates/H1.md`
§7, question 5; the user on #230: "CHA.11 + measure first (Recommended)"): CHA.11 as item 9,
and CH4.1's first step a measurement of the product conversions with a stop to ask (review
2026-11-19, A5: with the product φ step a high-frequency level gains about 2.3× at most).
Confirmed on 2026-11-19 by CH4.1a's sign-off (#234's question 1, the user: "Q1-3 as recommended. Merge when green"):
the measured product leaves an FFT about 1–2 % of the run, so items 10 and 11 keep their order.
Amended on 2026-11-24 at the H4 gate (`docs/helmholtz/gates/H4.md` §7, question 5; the user on
#258: "FFT, then H2 and H5 (Recommended)"): after the FFT track the Helmholtz family on the host,
H2 then H5; CHA.7a before H8; CH4.7, CH4.3f and CH4.0k stay off the list. Amended on the same day
by the gate's run (`gates/H4.md` §9; the user: "Keep H4 open, CH4.8 (Recommended)"): CH4.8 and
H4.G as item 11, before the FFT track. Amended on 2026-11-25 at the H4 gate's second run
(`gates/H4.md` §0.8, question 4; the user on #262: "CHA.10a, then FFT, H2, H5 (Recommended)"):
CHA.10a as item 12, before the FFT track. Amended on 2026-11-26 after CH4.6a2 (the user: "Yes. Add P2M
and L2P to the priority list as tasks"): CH4.9a and CH4.9b as item 14, before H2 (P2M and L2P were
13–31 % of an evaluation under the defaults on Kathleen, job 673083, against 8–17 % for M2M and L2L
on the diagonal levels). Amended on 2026-12-04 at the H2 gate (`docs/helmholtz/gates/H2.md` §7, questions
3 and 5; the user: "Accept all (Recommended)", "As above + CHA.8a"): with item 15 done, CHA.9a and CHA.8a
as item 16 and CH2.3f as item 17, before H5 (item 18); CH2.3g off the list. Amended on 2026-12-07 at the H5
gate (`docs/helmholtz/gates/H5.md` §7, questions 1, 3 and 4; the user: "Keep open (Recommended)", "Accept all
(Recommended)", "CHA.7a, H8, H7 (Recommended)"): CH5.4 and CH5.5 in item 18, before H5.G again; then CHA.7a
(item 19), H8 (item 20) and H7 (item 21). Amended on 2026-12-08 at the H5 gate's second run (`docs/helmholtz/gates/H5.md`
§0.8, questions 1 and 4; the user: "Close H5 (Recommended)", "CHA.15 pin+checks first (Recommended)"): item 18 done;
CHA.15 as item 19, before CHA.7a (item 20), H8 (item 21) and H7 (item 22).
Amended on 2026-12-12 by the plan to H9.G (above; the user: "The proposal looks good. All decisions as recommended, apart from the M6 timed run. All timed runs should be outside the M6"): items 21 to 23 are the three lanes and run side by
side; CH0.8b, CH0.5, H0.G, HR.G and H9 join the list; CHR.3 and CH8.1c are closed unrun; CH7.7 is added off the list.

1. CH4.0 The M2L rule's sparse-level term
2. CH4.0b The worst-box concentration
3. CH4.0c The degree rule beyond its measured range
4. CH4.0d1, CH4.0d1b, CH4.0d2, CH4.0d3 The Helmholtz leaf size (added on 2026-11-12, the user:
   "After CH4.0c (Recommended)"; it changes the trees that CH4.0's rule and CH4.4's and
   CH4.5's timings run on; split on 2026-11-13): the empty boxes, their build cost (added at
   CH4.0d1, next after it: #216's question 2, signed off 2026-11-13), the V pairs of few
   points, the sweep
5. CH4.0e The comparison under the default, and H4's expected gain (review A1 and B2; its
   sign-off is H4's go-ahead and order)
6. CH4.0h The Helmholtz build by part, and parallel; CH4.0i The coarse RCR levels (added on
   2026-11-16 by CH4.0e's sign-off); CH4.0j The exponential M2L's tables within a level in
   parts (added on 2026-11-16 by CH4.0h's sign-off)
7. CHA.1, CHA.2, CHA.3 The spikes out of the workspace, `unsafe` enforced, the superseded
   configuration removed
8. CH1.3d1, CH1.3d2 The diagonal form in extended precision (CONVENTIONS §3.15 "Signatures",
   CH4.2's trusted path; split on 2026-11-19)
9. CHA.11 The Helmholtz wave levels in one place (added on 2026-11-19 at the H1 gate, the
   user on #230: "CHA.11 + measure first (Recommended)"; review 2026-11-19, L1)
10. CH4.1 (CH4.1a, CH4.1b; split on 2026-11-19), CH4.2 (CH4.2a, CH4.2b1, CH4.2b2; split on 2026-11-19 and 2026-11-20), CH4.2c (CH4.2c1, CH4.2c2; added at CH4.2b2, its question 2, split on 2026-11-20), CH4.3 (CH4.3a–CH4.3e, CH4.3b as CH4.3b1 and CH4.3b2a–d; split on 2026-11-20; CH4.3b2d added at CH4.3b2b, its question 3; CH4.3c as CH4.3c1 and CH4.3c2, split on 2026-11-21; CH4.3c3 added at CH4.3c2, its question 3; CH4.3d as CH4.3d1 and CH4.3d2, split on 2026-11-22), CH4.4 (CH4.4a, CH4.4b; split on 2026-11-22), CH4.5 (CH4.1a first
    measures the product conversions against RCR and stops to ask before CH4.2 whether item 11
    moves ahead: review 2026-11-19, A5)
11. CH4.8 The constant density on W2 (CH4.8a, CH4.8b; split on 2026-11-24), then H4.G again
    (added on 2026-11-24 at the H4 gate; H4.G closed on 2026-11-25)
12. CHA.10a The report scripts' shared module (added on 2026-11-25 at the H4 gate's second run)
13. CH0.9 S9, CH4.6a the optional rustfft back end (CH4.6a1–a3; split on 2026-11-26). D7, signed off at CH0.9 (the user on #264,
    2026-11-26: "Q1-3 as recommended"), moved CHR.3 and CH4.6b, the FFTW route, off the list
14. CH4.9a (CH4.9a1, CH4.9a2a, CH4.9a2b; split on 2026-11-26 and 2026-11-27), CH4.9b (CH4.9b1, CH4.9b2; split on 2026-11-27) The Helmholtz leaf expansions P2M and
    L2P by SIMD kernels (added on 2026-11-26 after CH4.6a2, the user: "Yes. Add P2M and L2P to the
    priority list as tasks")
15. CH2.1 (CH2.1a–c; split on 2026-11-28), CH2.1e, CH2.2 (CH2.2a, CH2.2b1–b3, CH2.2b3a–b; split on 2026-11-28), CH2.2c, CH2.3 (CH2.3a–d, CH2.3d as CH2.3d1–d2; split on 2026-11-29 and 2026-11-30), CH2.1d (CH2.1d1–d3; split on 2026-12-01; CH2.1d2b added at CH2.1d2, its question 2; CH2.1d3 as CH2.1d3a–c, split on 2026-12-02; CH2.1d3c as CH2.1d3c1–c2, split on 2026-12-03), CH2.5 and H2.G Yukawa on the
    host (added on 2026-11-24 at the H4 gate; D4 signed off at CH2.1b; CH2.1d added at CH2.1b, after
    CH2.3, the user on #274, 2026-11-28: "Q1 and Q2 as recommended"; CH2.1e added at CH2.1c, after
    it, the user on #275, 2026-11-28: "Q1 and Q2 as recommended"; CH2.2c added at CH2.2b3b, before
    CH2.3, the user on #281, 2026-11-29: "Q1 as recommended"); done, H2.G closed 2026-12-04
16. CHA.9a (CHA.9a1–a3; split on 2026-12-04) The crate CLAUDE.md files cut to their rules (tetraleaf-exec's is cut off by the harness at
    line 1,703); CHA.8a `tests/helmholtz_fmm.rs` split into several MPI executables (added on 2026-12-04
    at the H2 gate; review 2026-12-03, K11 and T2)
17. CH2.3f (CH2.3f1, CH2.3f2; split on 2026-12-04) Yukawa's degree term under the M2L Auto runs (added on 2026-12-04 at the H2 gate; review
    2026-12-03, M24 and A14; before H5, whose CH5.1 reuses the rule); done, CH2.3f2 closed at CH2.3f1's
    sign-off
18. CH5.1 (CH5.1a–c; split on 2026-12-04; CH5.1c as CH5.1c1–c2, split on 2026-12-05), CH5.2, CH5.3 and H5.G Complex wavenumber (added on 2026-11-24 at the H4 gate);
    CH5.4 (CH5.4a, CH5.4b; split on 2026-12-07; CH5.4b as CH5.4b1–b2, split on 2026-12-07) and CH5.5, then H5.G again (added on 2026-12-07 at the H5 gate);
    done, H5 closed at the gate's second run on 2026-12-08
19. CHA.15 One toolchain, the device harnesses type-checked, the harness defaults held under damping (added on
    2026-12-08 at the H5 gate's second run; review 2026-12-08, U9, U10, T9; before H8, whose runs claim the defaults); done
20. CHA.7a (CHA.7a1, CHA.7a2; split on 2026-12-08) The Helmholtz build's steps named (review 2026-12-06, L1: `build` 922 lines; before H8 and H7, which
    both edit it); done
21. CH8.0 (CH8.0a–d; split on 2026-12-09; CH8.0c as CH8.0c1–c3, split on 2026-12-09; CH8.0c2 as CH8.0c2a–b, split on 2026-12-09), CHA.7 (CHA.7b–f; split on 2026-12-10, the user: "b–f as proposed (Recommended)"; CHA.7d as CHA.7d1–d2, split on 2026-12-11; CHA.7d3 added at CHA.7d2, the user on #329: "Q1-4 as recommended"; CHA.7d5 added at CHA.7d3, the user on #330: "Q1-3 as recommended"; CHA.7e as CHA.7e1–e2, split on 2026-12-11), CH8.1 (CH8.1a–c; split on 2026-12-12), CH8.1d (added at CH8.1a, the user on #333: "Q1-3 as recommended"), CH8.2, CH8.6 (added at CH8.2, the user on #347: "Before H8.G") and H8.G The distributed path (H8 has no open decision; CH8.0 removes the node
    budget's push to Rotation at 40 ranks per node); from 2026-12-12 the Kathleen lane: CH8.1b, CH8.1d,
    CH8.2 (with CH8.1c's weights), CH8.6, then HR.G, H0.G and H8.G in one gate run (closed 2026-12-14), then CH9.1b
    and CHA.20 (added at the gate, review 2026-12-14, G5); done
22. The locust lane (2026-12-12): CH7.5f, CH0.5, CH7.2 (with the device operator's skeleton; CH7.2a–c, split on 2026-12-13; CH7.2b as CH7.2b1–b2, split on 2026-12-13), CH7.3, CH7.1 (CH7.1a–b, then CH7.4, then CH7.1c; split on
    2026-12-15, the user: "a, b; c after CH7.4"), CH7.4, CH7.5d, CH7.5e, CH7.6 and H7.G The device path (D10 signed off on 2026-12-12: the transform as a GEMM, CH0.5 a
    bounded measurement; CH7.5e, then CH7.5d, leave H7.G's *Needs* if not merged by the night of 2026-12-16)
23. The Mac lane (2026-12-12): CH9.0a, CH0.8b, CH9.0b (CH9.0b1–b2; split on 2026-12-12), CH9.1a (CH9.1a1; CH9.1a2 off the list at CH9.1a1's question 3), CH9.1c and H9.G The dipoles, the census's final pass and
    the final comparison (CH9.1b is in the Kathleen lane; CH7.6 is its locust part)

Off the list, in file order: CH7.8 (added at CH7.1a's plan, the user, 2026-12-15: "Keep per-call regions (Recommended)"); CH4.6b (moved off at CH0.9 by D7, the user on #264, 2026-11-26: "Q1-3 as recommended"; it holds CHR.3's wrapper since 2026-12-12); CH4.0f (the user, 2026-11-12, on #211);
CH4.7 (added at CH4.5, its question 4; the user on #257, 2026-11-24: "Accept all 4 decisions as recommended."); CH4.3f (added at CH4.3b2c, off the list until CH4.5, kept off at CH4.5, its question 3, by the user on #257, 2026-11-24: "Accept all 4 decisions as recommended."; the user on #251, 2026-11-22: "Q1-5 as recommended"); CH4.2d (added at CH4.2b2, off the list until CH4.5, kept off at CH4.5, its question 2, by the user on #257, 2026-11-24: "Accept all 4 decisions as recommended."; the user on #239, 2026-11-20: "All 4 questions as recommended.");
CH4.0k (added at CH4.0h; the user, 2026-11-16, on #221: off the list; kept off at CH4.0j, on
#223); CH4.0l (added at CH4.0i;
the user, 2026-11-16, on #222: off the list);
CH4.0g (after CH4.0d1, through its *Needs*); CH6.1i (added at CH2.1d2b, its question 3); CH2.1d3d (added at
CH2.1d3b, its question 3); CH2.1d3c3 (added at CH2.1d3c2, its question 1, signed off 2026-12-03); CH2.3g
(added at the H2 gate, 2026-12-04); CH2.3h (added at CH2.3f1, its question 3, the user on #302, 2026-12-04: "Q1-4 as recommended"); CH7.7 (added on 2026-12-12 by the plan to H9.G, decision 7); CH9.1a2 and CH9.1d (CH9.1a1's question 3, 2026-12-13); CH9.0c (added at CH9.0b1, its question 1); CHA.4 to CHA.6, CHA.8 to CHA.10, CHA.12,
CHA.13, CHA.14 and CHA.16 (CHA.6 recommended before CH7.5d); CH8.3 (added at CH8.0c3); CH8.4 (added at CH8.0d); CHA.7d4 (added at CHA.7d2, the user on #329: "Q1-4 as recommended"); CHA.7d5 (added at CHA.7d3, the user on #330: "Q1-3 as recommended"); CH8.5 (added at CH0.8b); CH8.6c (added at
CH8.6's plan); CH8.7 and CH8.8 (added at the HR, H0 and H8 gate, 2026-12-14, the user: "Accept all (Recommended)"); CH8.9 (added at
CH8.8, the user, 2026-12-15: "Follow-up task (Recommended)").

## Decisions

The proposal's Section 12, plus D0. A decision is recorded here when the user takes it:
`signed off <YYYY-MM-DD>: <the answer as given>`.

| ID | Decision | Proposal's recommendation | Prepared by | Needed by | Status |
| --- | --- | --- | --- | --- | --- |
| D0 | Draft 0.8 of the proposal as the plan of record | as written; later changes by sign-off | review of draft 0.7 | every task | signed off 2026-10-26: as written |
| D1 | Target kD range and tolerances | for example kD ≤ 500 at 10⁻³ to 10⁻⁸ (proposal §12) | – | CH0.8b, CH3.0 | signed off 2026-10-31: kD ≤ 500 at 10⁻³ to 10⁻⁸, as recommended |
| D2 | Placement: modules in the layer crates (A) or separate crates (B) | A (§6.1) | – | CH1.2 | signed off 2026-10-29: A, modules in the layer crates, as recommended |
| D3 | f32 scope | f64 only until H7; then f32 for low-frequency configurations that pass an accuracy contract; high-frequency levels in f32 only if S6 finds stable classes | CH0.6 | CH7.1 | signed off 2026-11-06 (CH0.6, question 1; the user: "i agree with the recommendations"): as recommended, high-frequency levels may run the diagonal form in f32 at ε ≥ 10⁻⁴ for real k and weak damping, each class by the bound in u = 2⁻²⁴ with C_T = 0.18 and θ = 1/2, failing classes on RCR; f64 below 10⁻⁴ and for η ≈ 1; CH7.1 settles the f32 RCR and the low-frequency levels. Amended 2026-12-12 (the plan to H9.G, decision 7; the user: "The proposal looks good. All decisions as recommended, apart from the M6 timed run. All timed runs should be outside the M6"): at H7's close the Helmholtz device path is f64 only, on CUDA and the CPU runtime; f32 and Metal are refused at build; the f32 contracts are CH7.7, off the list; proposal §6.5 and §12 amended |
| D4 | Yukawa: its own operator type, or the wavenumber kind as a type parameter | one `HelmholtzOperator<T, K>` if CH2.1 shows no cost to the complex path | CH2.1b | CH2.2 | signed off 2026-11-28 (CH2.1b, question 1; the user on #274: "Q1 and Q2 as recommended"): one operator, the kind a field resolved at build (`HelmholtzOperator<T>`), read per level call or leaf body; the complex path's time unchanged within spread (`tetraleaf-validate/results/helmholtz-ch2-1b.md` §5); proposal §5.5, §6.3 and §12 amended |
| D5 | Source types of the first release | real and complex charges, potentials and gradients; dipoles once C6.4 exists for Laplace (note: Laplace dipoles were merged in Phase 6 T8 and T8d, so the condition is met) | – | CH1.1 | signed off 2026-10-29: charges now, dipoles later; §3.15 fixes real and complex charges with potentials and gradients, and dipoles get a later, separate task; that task is CH9.0, added at the H1 gate (the user, 2026-11-19, on #230: "Add CH9.0 (Recommended)") |
| D6 | Order of H4 and H6 | H6 first | H3.G | CH6.1, CH4.1 | signed off 2026-11-02 (H3 gate, question 2): "i agree with the recommendations", H6 first, as recommended; on the gate report's reason (§3.3): the calibrated degrees cut the low-frequency share of the far field at kD = 500 to about half (an estimate), and the FMM is slowest against FMM3D on low-frequency trees at tight ε, which H6 targets |
| D7 | Host back ends of the φ step | the product as default and reference; FFTW behind the optional `fftw` feature; rustfft if S9 finds it deterministic per box and faster, decided per machine | CH0.9 | CH4.6a, CHR.3, CH4.6b | signed off 2026-11-26: "Q1-3 as recommended" (#264; `spikes/fft-plans/SPIKE_REPORT.md` §6): the product the default and reference on every machine; rustfft the one optional FFT back end (CH4.6a), with a check across ranks and the M6's times; FFTW (CHR.3, CH4.6b) off the priority list, kept in the roadmap. Amended 2026-11-26 (CH4.6a2, questions 1–3; the user on #266: "Q1-3 as recommended"): rustfft on the product's grid (CH4.6a3 closed unrun), the time rule's costs the product's under either φ step, the M6's times not taken (the user: "Skip the M6"); proposal §6.7, §10 and §12 amended. Amended 2026-12-12 (the plan to H9.G, decision 5): CHR.3 closed unrun, its wrapper CH4.6b's; HR's gate without it; proposal §10 and §12 amended |
| D8 | Exponential M2L as a default on low-frequency levels | after CH6.2 | CH6.2h | CH7.5d | signed off 2026-11-08 (CH6.2h, questions 1–5; the user: "1–5 as recommended"): `Auto` takes the exponential M2L by default where p_l ≥ d_pw (Batched's crossover + 1; 12 on AVX-512 with two planes), CH6.1e's rule gives a quadrature (ε ≥ 10⁻⁶) and Im κ_l < 5π, f64 only; no boxes term (Batched's few-box levels to CH4.0); proposal §5.3 and §6.4 amended. Amended 2026-11-11 (CH6.1g, question 2; the user: "Lift for 10⁻⁸–10⁻⁷ only (Recommended)"): `Auto` also takes it at 10⁻⁸ ≤ ε < 10⁻⁷, where the rule runs iprec 3 at the raised degree max(p_l, 32), and not at 10⁻⁷ ≤ ε < 10⁻⁶ until CH6.1h; proposal §5.3 amended. Amended 2026-11-11 (CH6.1h, question 2; the user: "Lift it (Recommended)"): `Auto` also takes it at 10⁻⁷ ≤ ε < 10⁻⁶, with the raised degree on the M2L alone there (`PlaneWaveRaise::Rule`); proposal §5.3 amended. Amended 2026-11-22 (CH4.3b2c, question 3; the user on #251, 2026-11-22: "Q1-5 as recommended"): with the diagonal form's time rule the builder's default, a level of D8's rule in its range (k a ≥ 2.8) keeps the waves unless the form beats them at the level's resolving degree, then runs the cheaper of the form and RCR; proposal §5.3, §6.4 and §12 amended. Amended at H2.G (2026-12-04, C2; the user: "Close, accept all"): on real and complex k; on Yukawa Auto takes the waves by proposal §5.5's cost model per machine class (CH2.1d3b), without the 5π bound |
| D9 | What "within noise" means for Laplace's benchmarks (constraint 1) | the run-to-run spread of the Laplace baseline, repeated on each machine before the change, per benchmark; plus the C3S.4 throughput gate | – | CHR.2, CH2.0 | signed off 2026-10-26: as recommended, the measured spread of the baseline per benchmark and machine, plus the C3S.4 gate. Clarified 2026-10-26 (CHR.2): one-sided, slower than `main` by more than the spread fails, faster passes when the outputs are bit for bit identical; from CH2.0 on five runs per side in the order A B B A A B B A A B, the spread max − min of `main`'s five run medians, never pooled with the branch's. Amended 2026-10-31 (CH2.0, the user: "as recommended"): a failing row may be repeated once and the repeat counts, with both results reported. Amended 2026-10-31 (the machine move, the user: "Amend: M6 replaces M3 Max"): the M6 (`tools/m6/machine.md`) replaces the M3 Max as a machine of record, its C3S.4 reference `spikes/p2p-simd/results-m6.md`. Amended 2026-12-12 (the plan to H9.G, decision 3; the user: "All timed runs should be outside the M6"): no timed run on the M6; D9's machines are locust and Kathleen; proposal §12 amended |
| D10 | cubek-fft on the device | after S5: adopt, contribute upstream first, or keep the transform as a GEMM | CH0.5 | CH7.4 | signed off 2026-12-12 (the plan to H9.G, decision 6; the user: "All decisions as recommended"): keep the transform as a GEMM, taken before the spike; CH0.5 records the comparison as a bounded measurement and says whether a later task should reopen this; proposal §10 and §12 amended; CH0.5 (2026-12-13): R = 0.598 by the plan's reading (> 0.5), so no later task reopens it (`spikes/fft-device/SPIKE_REPORT.md` §6) |
| D11 | Maximum leaf width c_leaf | from S8: the largest c_leaf with P2P and leaf costs within 10 % of their best on W1 and W3 (expected 0.5 to 1) | CH0.8a | CH3.0 | signed off 2026-10-28: as recommended (CH0.8a report §9, question 1), c_leaf = 1 by the revised rule, the largest c_leaf with no high-frequency leaf on any workload at 10⁻⁶ and 10⁻⁸, replacing the rule of this row, which is degenerate; a first-pass value that CH0.8b may revise with S6's constants and S7's p; amended at CH4.0d3 (the user on #219, 2026-11-14: "I agree with the recommendation"): the builder's default c_leaf = 2 (`DEFAULT_C_LEAF`), `C_LEAF` = 1 stays the leaf rule's constant, CH4.3 re-decides; amended 2026-11-22 at CH4.3e (the user on #253: "Q1-3 as recommended"): the builder's default c_leaf = 4, leaves on levels of k a ≥ 2.8 accepted (the leaf operators independent of the regime; proposal §3.7, §5.1, §5.7) |
| D12 | The reference workloads | the set of §9.1 | CH0.8a | CH2.1 | signed off 2026-10-28: as recommended (CH0.8a report §9, question 2), the workloads of §9.1 unchanged, with W3 at 10⁶ points and kD = 500 named as the node-budget and leaf-rule-cost case |
| D13 | RLST's `fftw_mkl` back end | – | – | – | withdrawn (RLST ≥ 0.11 has none) |
| D14 | Ownership and schedule of Phase HR | – | – | – | closed (RLST 0.11.0 and 0.12.0) |

## HR: RLST's FFTW interface and its adoption

**Gate:** tetraleaf on RLST 0.12 with Laplace unchanged; the FFTW of every machine recorded;
the optional FFTW wrapper of the φ step behind its feature. Amended on 2026-12-12 (the plan to H9.G,
decision 5): the wrapper is CH4.6b's, off the list (D7), and no part of this gate.
Condensed at the gate (2026-12-14); the lines in full in `git show 28debd14:docs/helmholtz/roadmap.md`.

- [x] **CHR.1 RLST's FFTW rework.** Done in RLST 0.11.0 (2026-10-25) and 0.12.0 (2026-10-26).
- [x] **CHR.2 Move to RLST 0.12.** #125. Both pins 0.12.0 with no source change, green-kernels' `[patch]` on 0.10.2;
  Laplace 48 outputs byte for byte, D9 within noise; the licence check in CI. Report `tetraleaf-validate/results/helmholtz-chr-2.md`.
- [x] **CHR.4 FFTW on the machines.** #127. FFTW ≥ 3.3.10 in both precisions on every machine, RLST's `fftw_system`
  tests and `fftw_determinism` passing; `tools/*/machine.md`. Report `tetraleaf-validate/results/helmholtz-chr-4.md`.
- [x] **CHR.3 FFTW wrapper of the φ step.** Closed unrun on 2026-12-12 (the plan to H9.G, decision 5, under D7): CH4.6b's,
  off the list.
- [x] **HR.G Gate.** Report `docs/helmholtz/gates/HR.md`; review `docs/reviews/2026-12-14-H8.md` (one gate run with H0 and
  H8, `gates/H8.md`). Closed 2026-12-14 (the user, 2026-12-14: "Close all three (Recommended)", "Apply C1–C4 (Recommended)", "Accept all (Recommended)", "Keep CH9.1d off (Recommended)"); CH4.6b stays off the list.

## H0: Spikes

**Gate:** S1–S9 answered, each with a `SPIKE_REPORT.md`; the decisions they prepare (D3,
D7, D10, D11, D12) put to the user.
Condensed at the gate (2026-12-14); the lines in full in `git show 28debd14:docs/helmholtz/roadmap.md`.

- [x] **CH0.1 S1: rotation blocks at large degree.** #128, `spikes/rotation-blocks/SPIKE_REPORT.md`: the Gumerov–Duraiswami
  recursion in the orthonormal real basis, orthogonal and accurate to p = 1000.
- [x] **CH0.2 S2: coaxial coefficients.** #129, `spikes/coaxial/SPIKE_REPORT.md`: (S|R), (S|S), (R|R) by recursion to
  p, k a = 300, real, complex and imaginary k; the halving symmetry.
- [x] **CH0.3 S3: radial functions.** #130, `spikes/radial/SPIKE_REPORT.md`: j, h, i, k on every operator's range; §3.4's
  scaling chosen.
- [x] **CH0.8a S8: workload census, first pass.** #131, `spikes/census/SPIKE_REPORT.md`: c_leaf and the workloads.
  *Sign-off:* D11, D12 (2026-10-28).
- [x] **CH0.7 S7: truncation under realistic geometry.** #134, `spikes/truncation/SPIKE_REPORT.md`: p(k a, ε, operator)
  with margin on all 316 offsets.
- [x] **CH0.6 S6: stability of the diagonal form.** #191, `spikes/diagonal/SPIKE_REPORT.md`: C_T, θ, the classes on RCR,
  the f32 verdict. *Sign-off:* D3 (2026-11-06; §3.5, §3.6 amended).
- [x] **CH0.8b S8: workload census, final pass.** #339, `spikes/census/SPIKE_REPORT.md` Part 2; record
  `docs/helmholtz/tasks/CH0.8b.md`: the defaults' census replaced §7; CH0.5's range 64–1024; CH8.5 off the list (Q1–3,
  2026-12-12).
- [x] **CH0.9 S9: FFT plans, bits and host timing.** #264, `spikes/fft-plans/SPIKE_REPORT.md`: per-box plans keep a box's
  bits; FFTW 0.04–0.25×, rustfft 0.05–0.32× the product. *Sign-off:* D7 (2026-11-26; §6.7 amended).
- [x] **CH0.4 S4: plane-wave quadratures per k w_l.** #178, `spikes/pw-quadrature/SPIKE_REPORT.md`: FMM3D's source and a
  generator for this library.
- [x] **CH0.5 S5: cubek-fft for the φ step.** #346, `spikes/fft-device/SPIKE_REPORT.md`; record
  `docs/helmholtz/tasks/CH0.5.md`: cubek-fft f64 2·10⁻⁷ (an f32 2π; fixed 2–4·10⁻¹⁶), R = 0.598 on the H100, D10 kept.
- [x] **H0.G Gate.** Report `docs/helmholtz/gates/H0.md`; review `docs/reviews/2026-12-14-H8.md` (one gate run with HR and
  H8, `gates/H8.md`). Closed 2026-12-14 (the user, 2026-12-14: "Close all three (Recommended)", "Apply C1–C4 (Recommended)", "Accept all (Recommended)", "Keep CH9.1d off (Recommended)").

## H1: Conventions, math, reference

**Gate:** CONVENTIONS §3.15 signed off; `tetraleaf-math` and `tetraleaf-ref` carry the Helmholtz
family, checked against FMM3D's fixtures.

Its ticked lines were condensed at H1.G (2026-11-19, as at H6.G); each task's full line is in
its record or report and its progress entry (`docs/helmholtz/progress.md`), and in this file's
history (`git show 8475009:docs/helmholtz/roadmap.md`).

- [x] **CH1.4 FMM3D convention check and fixtures.** Report:
  `tetraleaf-validate/results/helmholtz-ch1-4.md`; fixtures `tetraleaf-ref/fixtures/helmholtz_fmm3d.json`.
  FMM3D computes the draft's q e^{ikr}/(4πr) for real, complex and imaginary k (one of 16
  candidates, to 2.6e-16); R12: `hfmm3d` reliable for imaginary zk at κD ≤ 30 and eps ≥ 10⁻⁶.
  Signed off 2026-10-28, "1–3 as recommended" (CH2.5 limited to where FMM3D met its eps).
- [x] **CH1.1 CONVENTIONS §3.15.** Record: `docs/helmholtz/tasks/CH1.1.md`. §3.15 and
  `CONVENTION_VERSION = 3`, `tools/fixtures/check_3_15.py` (101 checks); 4πik on M2L, M2P and
  P2L, the stored coefficients with e^{∓β_l}. Signed off 2026-10-29 with D2 and D5.
- CH1.2 `tetraleaf-math`: harmonics, radial functions, rotation blocks. Split on 2026-10-29 into
  CH1.2a–c, one per spike (S1, S3, S2).
- [x] **CH1.2a Orthonormal harmonics and rotation blocks.** Record: `docs/helmholtz/tasks/CH1.2a.md`.
  `tetraleaf_math::orthonormal`; against mpmath to n = 1000 (5.7e-14), blocks orthogonal to
  4.3e-14.
- [x] **CH1.2b Radial functions and scaling.** Record: `docs/helmholtz/tasks/CH1.2b.md`.
  `tetraleaf_math::radial` and `Complex` (`num-complex`, signed off 2026-10-30); against mpmath on
  every operator's range (7.1e-14), Yukawa's relations bit for bit.
- [x] **CH1.2c Coaxial coefficients.** Record: `docs/helmholtz/tasks/CH1.2c.md`; report
  `tetraleaf-validate/results/helmholtz-ch1-2c.md`. `tetraleaf_math::coaxial`, recursion and projection by
  §3.15's rule; one shift table for M2M and L2L (signed off 2026-10-30, "1 and 2 as
  recommended").
- CH1.3 `tetraleaf-ref`: oracle, reference operators, translations, the diagonal form. Split on
  2026-10-30 into CH1.3a–d; CH1.3d deferred after CH0.6 and split on 2026-11-19 into CH1.3d1–d2.
- [x] **CH1.3a Direct-sum oracle.** Record: `docs/helmholtz/tasks/CH1.3a.md`.
  `tetraleaf_ref::helmholtz::p2p`; FMM3D's fixtures to 9.9e-16, k → 0 within §9's tolerances,
  Yukawa two ways bit for bit.
- [x] **CH1.3b Leaf operators.** Record: `docs/helmholtz/tasks/CH1.3b.md`.
  `tetraleaf_ref::helmholtz::{leaf, Level, Workspace}` in §3.15's stored form; series at
  round-off, k → 0 within 0.54 of the bound, finite at Im(k) a = 1000.
- [x] **CH1.3c Translations.** Record: `docs/helmholtz/tasks/CH1.3c.md`.
  `tetraleaf_ref::helmholtz::{rcr, direct}`; RCR against direct 8.4e-15 over the 316 offsets,
  Yukawa two ways 9.5e-15; the damping finding went to CH2.3 at H1.G.
- [x] **CH1.3d1 The diagonal form in tetraleaf-ref.** Record: `docs/helmholtz/tasks/CH1.3d1.md`.
  `tetraleaf_ref::helmholtz::diagonal`, against RCR within 2E on the 34 classes (k a 2.83–54,
  p 7–82). "≤ 2E" and the split signed off 2026-11-19 on #228.
- [x] **CH1.3d2 CONVENTIONS §3.15 revised.** Record: `docs/helmholtz/tasks/CH1.3d2.md`.
  `CONVENTION_VERSION` 4: "Signatures", "Level units", "Exponential M2L" exempt, Fₖ, §3.9's M2L
  range; proposal §3.1, §3.4, §4 amended. Signed off 2026-11-19 on #229 ("All signed off").
- [x] **H1.G Gate.** `/milestone-gate H1`. Report: `docs/helmholtz/gates/H1.md`; review
  `docs/reviews/2026-11-19-H1.md`. Closed 2026-11-19 (the user on #230, every question as
  recommended): the proposal amended (C1–C3, its Appendix A; C4 in the CH4.0e line); CH9.0
  (D5's dipoles) added; the review's triage applied (CHA.11, CHA.12 and the "Also" lines);
  CHA.11 on the priority list before CH4.1. *Needs:* every task above.

## H2: Yukawa on the host

**Gate:** CH2.5, Yukawa against FMM3D (or skipped with its reason).

Closed 2026-12-04 (`docs/helmholtz/gates/H2.md`; review `docs/reviews/2026-12-03-H2.md`). Its ticked
lines were condensed at H2.G; each task's full line is in its record or report and its progress entry
(`docs/helmholtz/progress.md`), and in this file's history (`git show 719be362:docs/helmholtz/roadmap.md`).

- [x] **CH2.0 Laplace's real host drivers made generic over the kernel.** Report:
  `tetraleaf-validate/results/helmholtz-ch2-0.md`. `src/driver.rs` over `HostKernel`; Laplace bit for bit on
  three machines, within D9 but two Kathleen rows (code placement, accepted).
- CH2.4 Yukawa P2P in `tetraleaf-simd`. Split on 2026-10-31 into CH2.4a and CH2.4b (the user, "Split a/b").
- [x] **CH2.4a The vectorised exponential.** Report: `tetraleaf-validate/results/helmholtz-ch2-4a.md`.
  `tetraleaf_simd::exp`, within 4 u_T on every ISA; the existing entry points instruction for instruction.
- [x] **CH2.4b Yukawa P2P on a shared skeleton.** Report: `tetraleaf-validate/results/helmholtz-ch2-4b.md`.
  `P2pKernel::evaluate_yukawa` on Laplace's skeleton; 2.3–4.5× Laplace's per pair, faster than
  green-kernels'; Laplace's P2P instruction for instruction, C3S.4 95–101 %.
- [x] **CH2.1 The real `HelmholtzOperator` path.** Done with CH2.1a–c and e. Split on 2026-11-28.
- [x] **CH2.1a Yukawa's RCR and dense M2L tables.** Record: `docs/helmholtz/tasks/CH2.1a.md`. One-plane real
  tables against `rcr`'s `_yukawa` forms within 6.7e-15 per unit of conditioning.
- [x] **CH2.1b The Yukawa operator and FMM.** Report: `tetraleaf-validate/results/helmholtz-ch2-1b.md`. 114
  cases within ε (W1, W3, W4, κD 10⁻²–10³); real and complex k bit for bit. Signed off on #274: D4 one
  operator; CH2.1d added.
- [x] **CH2.1c Yukawa's batched P2M.** Report: `tetraleaf-validate/results/helmholtz-ch2-1c.md`. 1.0000× the
  per-point path's errors, P2M 0.29–0.34×. Signed off on #275: CH2.1e added.
- [x] **CH2.1e Yukawa's batched L2P.** Report: `tetraleaf-validate/results/helmholtz-ch2-1e.md`. 1.0000× the
  reference leaves' errors, L2P 0.21–0.28×.
- [x] **CH2.1d Yukawa's Batched, Classes and exponential M2L, and Auto.** Done with CH2.1d1–d3 and CH2.1d2b.
  Split on 2026-12-01.
- [x] **CH2.1d1 Yukawa's Batched and Classes M2L.** Record: `docs/helmholtz/tasks/CH2.1d1.md`. One-plane
  tables; Batched Dense's bits, Classes within 6.8e-15.
- [x] **CH2.1d2 The exponential M2L for k = iκ.** Report: `tetraleaf-validate/results/helmholtz-ch2-1d2.md`.
  FMM3D's quadratures on the imaginary axis, a named setting; within ε, the 1.1× ratio missed on 15 of 102.
  Signed off 2026-12-02 ("Q1-4 as recommended"): CH2.1d2b added.
- [x] **CH2.1d2b Yukawa's precision by the term's tolerance.** Report:
  `tetraleaf-validate/results/helmholtz-ch2-1d2b.md`. The waves read ε_l; misses 15 → 9, each named. Signed
  off 2026-12-02 ("Q1-3 as recommended"): CH6.1i off the list.
- [x] **CH2.1d3 Auto on Yukawa, and the near rules' costs.** Done with CH2.1d3a–c. Split on 2026-12-02.
- [x] **CH2.1d3a Auto's Batched rule on Yukawa.** Report: `tetraleaf-validate/results/helmholtz-ch2-1d3a.md`.
  Batched where p_l ≤ 14 (x86) or 12 (NEON) and m̂ ≥ m*; 0.869–0.945× Rotation at 10⁶. Signed off
  2026-12-03 ("Q1-3 as recommended"); §5.5 amended.
- [x] **CH2.1d3b Auto's waves on Yukawa.** Report: `tetraleaf-validate/results/helmholtz-ch2-1d3b.md`. The
  waves by a cost model per class; 0.945× (AVX-512) Auto without waves, worst box 70.51 → 36.05 ε. Signed
  off 2026-12-03 ("Q1-4 as recommended"); §5.5 amended; CH2.1d3d off the list.
- [ ] **CH2.1d3d The waves' halving on Yukawa.** *Done when:* the exponential M2L on Yukawa's real path uses
  the waves' conjugate symmetry (half the outgoing waves, merge and shift and conversions), bit-identity of
  the level call kept across threads and ranks, the FMM's errors within 1.01× and times against CH2.1d3b's
  where Auto keeps waves (their share of the evaluation a median 0.15–0.33, at most 0.48: CH2.1d3b §6).
  *Needs:* CH2.1d3b. *Machines:* Kathleen, locust. Off the priority list (CH2.1d3b's question 3, signed
  off 2026-12-03: "Q1-4 as recommended").
- CH2.1d3c The near rules' costs on Yukawa. Split on 2026-12-03 into CH2.1d3c1–c2.
- [x] **CH2.1d3c1 Yukawa's near-rule constants.** Report: `tetraleaf-validate/results/helmholtz-ch2-1d3c1.md`.
  Yukawa's own `VCosts` and `WxCosts` per class; 0.99× the complex path's constants, within ε. Signed off
  2026-12-03 ("Q1-2 as recommended").
- [x] **CH2.1d3c2 The V rule on Yukawa priced by the M2L the operator runs.** Report:
  `tetraleaf-validate/results/helmholtz-ch2-1d3c2.md`. `YukawaVPrice::Chosen` opt-in (evaluation
  0.97–0.98×, build 1.20–1.42×). Signed off 2026-12-03 ("Q1–3 as recommended"): `Before` stays, CH2.1d3c3
  off the list.
- [ ] **CH2.1d3c3 The V rule on Yukawa priced by the M2L run, in one plan.** *Done when:* the operator's
  choice per level on Yukawa under Auto predicted before the plan (its level and diagonal shapes counted
  from the octree's keys and the point counts, as CH4.3b2d's `leaf_v_shapes` counts a raised level's V
  lists, at `Before`'s rule), the plan built once priced by it; the choice after the plan against the
  prediction (levels that differ, named), the FMM's errors within ε and `NEAR_ERROR_BOUND` at a fixed M2L
  per level, the evaluation against `YukawaVPrice::Chosen` and the build against `Before` on CH2.1b's cases
  and CH2.1d3b's sweep. Also (the H2 gate's triage, the user, 2026-12-04: "Accept all (Recommended)"; review 2026-12-03, B23): Yukawa's Rotation per pair refitted with its intercept bounded by the complex path's (x86: 1700 + 4.2 q³ ns against 800 + 6.0 q³; at p = 7 the intercept is 44 % of the price). *Needs:* CH2.1d3c2. *Machines:* Kathleen, locust. Added at CH2.1d3c2 (its
  question 1, signed off 2026-12-03 as recommended: off the priority list).
- [x] **CH2.2 Per-level tables with per-level cache keys.** Done with CH2.2a, CH2.2b (b1–b3, b3a–b) and
  CH2.2c. Split on 2026-11-28.
- [x] **CH2.2a The RCR tables per level in a store.** Report: `tetraleaf-validate/results/helmholtz-ch2-2a.md`.
  `TableStore`; an octave reuses levels 3–6. Signed off on #277: no on-disk store, §6.3 and §7 amended.
- [x] **CH2.2b The M2L tables per level in the store.** Done with CH2.2b1–b3. Split on 2026-11-28.
- [x] **CH2.2b1 The RCR M2L tables only where an RCR pair reads them.** Report:
  `tetraleaf-validate/results/helmholtz-ch2-2b1.md`. RCR tables 0.24–0.27× under the defaults.
- [x] **CH2.2b2 The diagonal form's tables per level in the store.** Record: `docs/helmholtz/tasks/CH2.2b2.md`.
- [x] **CH2.2b3 Dense, Classes, Batched and the exponential M2L in the store, and the sweep.** Done with
  CH2.2b3a and CH2.2b3b. Split on 2026-11-28.
- [x] **CH2.2b3a Dense, Classes, Batched and the exponential M2L in the store.** Record:
  `docs/helmholtz/tasks/CH2.2b3a.md`.
- [x] **CH2.2b3b The harness's table reports and the sweep.** Report:
  `tetraleaf-validate/results/helmholtz-ch2-2b3b.md`. Warm tables 0.67–0.81× cold; CH2.2c added (#281).
- [x] **CH2.2c One store build per operator.** Report: `tetraleaf-validate/results/helmholtz-ch2-2c.md`. The
  capped sweep reuses what the uncapped one does.
- [x] **CH2.3 Pruning and the calibration of p_l.** Done with CH2.3a–d (CH2.3d as d1–d2). Split on
  2026-11-29.
- [x] **CH2.3a The pruning rule and its level calls.** Record: `docs/helmholtz/tasks/CH2.3a.md`. `Pruning`,
  `pruned_levels`; the same levels on every rank.
- [x] **CH2.3b The f64 range of RCR's translations refused.** Record: `docs/helmholtz/tasks/CH2.3b.md`
  (review 2026-11-19, M13). The §3.15 statement with CH9.0a's version bump (#284; moved from CH7.1 on 2026-12-12).
- [x] **CH2.3c θ_D calibrated, and pruning by default.** Report: `tetraleaf-validate/results/helmholtz-ch2-3c.md`.
  θ_D = 0.01 on 1,128 cases. Signed off on #285: pruning the default, §5.5 amended, CH2.3e off the list.
- [ ] **CH2.3e The pruned levels' zeros left out of the exchanges.** *Done when:* the multipole
  exchanges and the replicated top's all-gather move no multipole of a pruned level, the outputs bit
  for bit those before at 1–80 ranks, and the evaluation at 40 and 160 ranks timed against them.
  CH2.3c measured the zeros at 8–33 % of the remote multipoles (W3 at 10⁶, 40 ranks, κD 100–1000,
  10⁻⁶; report §5) with the evaluation already 0.96–0.99× the off run's. `tetraleaf-plan`'s
  interface (its exchange lists by level). *Needs:* CH2.3c. *Machines:* Kathleen. Added at CH2.3c
  (its question 3; the user on #285, 2026-11-30: "Q1-3 as recommended"), off the priority list.
- CH2.3d The calibration of p_l on Yukawa, on the worst cases. Split on 2026-11-30 into CH2.3d1–d2.
- [x] **CH2.3d1 Yukawa's degrees measured, and a rule in κ a₀.** Report:
  `tetraleaf-validate/results/helmholtz-ch2-3d1.md`. The plateau at a tolerance by κ a₀ (`CH2_3D1`). Signed
  off on #286: §3.5 and §5.5 amended.
- [x] **CH2.3d2 Yukawa's degrees on the worst cases, and the default.** Report:
  `tetraleaf-validate/results/helmholtz-ch2-3d2.md`. The term the default with c₂ = 0.10; random charges
  1.16×. Signed off on #287: §3.5 and §5.5 amended.
- CH2.3f Yukawa's degree term under the M2L Auto runs. Split on 2026-12-04 into CH2.3f1 (what the term
  compensates, the levels under Auto per class, the remedy for sign-off) and CH2.3f2 (the remedy). The line as
  added at H2.G: Review 2026-12-03, M24 and A14. The term
  was calibrated with RCR on every level (CH2.3d1, CH2.3d2) before Auto took waves on Yukawa (CH2.1d3b), and
  at the same degrees the constant density's worst box at κD = 500, 10⁻⁸ fell from 86.5 ε to 0.22 ε once the
  waves ran (CH2.5 §4). *Done when:* what the term compensates measured on W1@16's constant density at
  κD = 300, 500 and 1000, 10⁻⁸ (`helmholtz_boxes`: named PlaneWave under the plateau, `ch4-8b`, and under the
  default; Rotation with level 5 pruned; level 5's M2L alone raised); the levels rescanned under the M2L Auto
  runs, per machine class; the term kept, relaxed on the levels that run waves, or Auto preferring the waves
  or pruning where the term raises the degree, within ε and §9.1's bound on CH2.3d2's worst trees and
  CH2.1b's cases, its cost on random charges against today's 1.16×; proposal §3.5 and §5.5 stated as
  measured. Also (review 2026-12-03, A16): the worst trees under AVX2's class (an ISA setting of
  `helmholtz_boxes`, on Kathleen); the gate measured AVX-512 (36.05 ε) and NEON (24.0 ε; `gates/H2.md` §1.7).
  Also (review 2026-12-03, A17): with potentials only, whether the term is needed (φ's worst box 0.13 ε
  where ∇φ's is 36.05 ε). *Needs:* CH2.5. *Machines:* Kathleen, locust. *Sign-off:* the term. Added at H2.G
  (the user, 2026-12-04: "Accept all (Recommended)"), on the priority list after CHA.9a and CHA.8a.
- [x] **CH2.3f1 What Yukawa's degree term compensates, and the levels under Auto per class.** Report:
  `tetraleaf-validate/results/helmholtz-ch2-3f1.md`. The term compensates mostly the truncated (S|R) M2L under
  damping (and a residual the waves share at κD 100–300); the default within ε and the bound on NEON, AVX-512
  and AVX2 (at most 37.5 ε). Signed off on #302 (the user on #302, 2026-12-04: "Q1-4 as recommended"): the term kept; §3.5
  and §5.5 amended; CH5.1's Also; CH2.3h off the list; CH2.3f2 closed.
- [x] **CH2.3f2 Yukawa's degree term as signed off at CH2.3f1.** Closed on #302 by CH2.3f1's question 4
  (the user on #302, 2026-12-04: "Q1-4 as recommended"): the term kept, so no default changes and the calibrations made under its degrees (CH2.1d3a,
  CH2.1d3b, CH2.1d3c1) still bind; proposal §3.5 and §5.5 as measured, named Rotation with the near rules
  off stated as outside the term's cover.
- [ ] **CH2.3g Pruning by the points' spacing.** Review 2026-12-03, A15. The rule's
  e^{−κ (w_l − w_leaf)} w_leaf / w_l is 1 at the coarsest occupied leaf level for every κ, so at large
  κ w_leaf a far field that carries nothing is computed (W3 at 10⁶, κD = 1000: errors at P2P's floor at
  every ε, the evaluation 0.52–1.91 s). *Done when:* a second clause prunes a level, the leaf level
  included, where e^{−κ w_l} lies below θ_D ε of the kernel at an agreed spacing (from the mean points per
  occupied leaf, all-reduced; constraint 9), the same levels on every rank; within ε on CH2.3c's 1,128
  cases and trees of sparse leaves; the evaluation against today's. *Needs:* CH2.3c. *Machines:* Kathleen.
  Added at H2.G (the user, 2026-12-04: "Accept all (Recommended)"), off the priority list.
- [ ] **CH2.3h Yukawa's plateau when no gradients are asked.** CH2.3f1 (review 2026-12-03, A17): on the
  plateau φ is within ε and §9.1's bound on CH2.3d2's worst trees on every class (ℓ2 at most 0.05 ε, worst
  box at most 10.6 ε); the term serves ∇φ. *Done when:* Yukawa's degree rule takes the plateau where the
  build asks for no gradients, the same on every rank (constraint 9); within ε and the bound in φ on
  CH2.3d2's worst trees and CH2.1b's cases on AVX-512, AVX2 and NEON; its time against the term on random
  charges (W1 and W3 at 10⁶, Kathleen, A B B A); the calibrations made under the term's degrees (CH2.1d3a,
  CH2.1d3b, CH2.1d3c1) stated still binding or re-opened. Also (the H5 gate's triage, the user, 2026-12-07: "Accept all (Recommended)"; review 2026-12-06, A18): complex k
  too, whose term over-solves densities whose field does not cancel by 10²–10³× in ε (random charges at Re kD ≥ 100,
  CH5.3 §2); the plateau, or the term by the field's norm of CH5.4, where no gradients are asked. Also (the H5 gate's second run, its triage, the user, 2026-12-08: "Accept all (Recommended)"; review 2026-12-08, A23): the field-norm part alone (CH5.1b's ramp not as a floor) on CH5.4b2's `ends` and CH5.1b's grid, where the ramp tightens 10.4× at Im kD ≈ 1 against a need of 1–2.7×. *Needs:* CH2.3f1. *Machines:* Kathleen, locust.
  *Sign-off:* the default. Added at CH2.3f1 (its question 3, the user on #302, 2026-12-04: "Q1-4 as recommended"), off the priority list.
- [x] **CH2.5 Gate: Yukawa against FMM3D.** Report: `tetraleaf-validate/results/helmholtz-ch2-5.md`. Ours
  within ε at all 48 gate points and 69 with the worst density; FMM3D within 2× eps in R12's region on random
  charges, its ∇φ missing inside it on the constant density. Signed off on #295: R12, §9.1, §9.2 amended.
- [x] **H2.G Gate.** `/milestone-gate H2`. Report: `docs/helmholtz/gates/H2.md`; review
  `docs/reviews/2026-12-03-H2.md`. Closed 2026-12-04 (the user, every question as recommended but the
  priority list, "As above + CHA.8a"): the proposal amended (C1–C4, its Appendix A); the gate's runs on the
  M6 (W3, W4 and the worst trees under NEON's class, within ε and the bound); the review's triage applied
  (CH2.3f, CH2.3g, CHA.9a, CHA.8a and the "Also" lines); CHA.9a, CHA.8a and CH2.3f on the priority list
  before H5. *Needs:* every task above.

## H3: Helmholtz on the host, RCR on every level

**Gate:** CH3.6, RCR on every level against FMM3D. The first Helmholtz deliverable, correct
at any kD.

Closed 2026-11-02 (`docs/helmholtz/gates/H3.md`). Its ticked lines were condensed at H6.G
(2026-11-12, the user: "Condense the roadmap"); each task's full line is in its record or
report and its progress entry (`docs/helmholtz/progress.md`), and in this file's history
(`git show ca938a5:docs/helmholtz/roadmap.md`).

- CH3.0 Builder: the leaf rule and complex densities. Split on 2026-10-31 into CH3.0a–c (the
  user, "Split a/b/c, proceed").
- [x] **CH3.0a tetraleaf-octree's maximum leaf width.** Record: `docs/helmholtz/tasks/CH3.0a.md`.
  `OctreeOptions::with_min_leaf_level`, default none; Laplace's outputs byte for byte (the
  user: "Bytes only, no D9").
- [x] **CH3.0b The Helmholtz builder's leaf rule.** Record: `docs/helmholtz/tasks/CH3.0b.md`.
  No leaf wider than c_leaf λ on W1–W4 over D1's range; W1–W4 in `tetraleaf-validate`.
- [x] **CH3.0c Complex densities.** Record: `docs/helmholtz/tasks/CH3.0c.md`. Complex charges
  in, split potentials and gradients out, one complex expansion per vector.
- [x] **CH3.5 The shared drivers extended to complex expansions.** Record:
  `docs/helmholtz/tasks/CH3.5.md`. Closed as a record on 2026-11-01 (the user, "Close as a
  record"): no driver change needed; the batched two-plane case moved to CH3.2.
- CH3.1 Complex planes and RCR on every level. Split on 2026-11-01 into CH3.1a–c (the user,
  "a/b/c").
- [x] **CH3.1a The Helmholtz operator.** Record: `docs/helmholtz/tasks/CH3.1a.md`.
  `HelmholtzOperator` on the shared drivers, real and complex k and charges, every body
  against `tetraleaf_ref::helmholtz`; Yukawa refused.
- [x] **CH3.1b The Helmholtz FMM.** Record: `docs/helmholtz/tasks/CH3.1b.md`. The point
  pipeline shared with `Fmm` (`src/pipeline.rs`); bit for bit across threads and ranks;
  Laplace bit for bit, minimal D9 on the M6 (the user).
- [x] **CH3.1c The acceptance runs.** Report: `tetraleaf-validate/results/helmholtz-ch3-1c.md`.
  `helmholtz_accuracy`; 61 cases within ε, deterministic.
- CH3.2 Dense, Classes and Batched where the node budget allows. Split on 2026-11-02 into
  CH3.2a–c; CH3.2d added at CH3.2c's sign-off.
- [x] **CH3.2a Dense.** Report: `tetraleaf-validate/results/helmholtz-ch3-2a.md`. Rotation to
  rounding, per pair faster only to p ≈ 6; opt-in.
- [x] **CH3.2b Classes.** Report: `tetraleaf-validate/results/helmholtz-ch3-2b.md`. Dense to
  rounding, tables about 18× smaller, faster than Rotation per pair only to p = 4; opt-in.
- [x] **CH3.2c Batched, and the measurements per p.** Report:
  `tetraleaf-validate/results/helmholtz-ch3-2c.md`. Its own block (the user: "Own Helmholtz block",
  "Split planes, 2n²"); fused, ahead of Rotation per pair to p ≈ 10 (M6, locust), 15 (Kathleen).
- [x] **CH3.2d The M2L rule per level.** Report: `tetraleaf-validate/results/helmholtz-ch3-2d.md`.
  `HelmholtzM2l::Auto` by degree and machine class, the builder's default (signed off
  2026-11-02); best on 34 of 36 rows, one miss at 1.106 (CH4.0).
- [x] **CH3.3 Calibration of p_l over (k a_l, ε).** Report:
  `tetraleaf-validate/results/helmholtz-ch3-3.md`. `DegreeRule::CALIBRATED` the default (the user:
  "Calibrate, new default", "Both branches", "ε/2, verify ≤ ε"); S7 an upper bound.
- CH3.4 Helmholtz P2P, real and complex k. Split on 2026-11-01 into CH3.4a–c.
- [x] **CH3.4a The vectorised sine and cosine.** Record: `docs/helmholtz/tasks/CH3.4a.md`.
  `tetraleaf_simd::sincos`, within 4 u_T for |θ| ≤ 2¹⁰ on every ISA.
- [x] **CH3.4b Helmholtz P2P on the skeleton.** Report:
  `tetraleaf-validate/results/helmholtz-ch3-4b.md`. `evaluate_helmholtz`, contract (32 + 12|k|r) u_T;
  Laplace instruction for instruction, D9 on Kathleen within noise.
- [x] **CH3.4c The Helmholtz operator's P2P.** Record: `docs/helmholtz/tasks/CH3.4c.md`.
  The operator's P2P on the vectorised kernel, the reference kept as the trusted path.
- [x] **CH3.6 Gate: RCR on every level against FMM3D.** Report:
  `tetraleaf-validate/results/helmholtz-ch3-6.md`. Ours within ε on all 57 case × ε points (largest
  0.63 ε), Kathleen jobs 617649–617651.
- [x] **H3.G Gate.** `/milestone-gate H3`. Report: `docs/helmholtz/gates/H3.md`. Closed
  2026-11-02 (the user, "i agree with the recommendations"): D6 signed off (H6 first); the
  proposal amended (C1–C6, its Appendix A); CH4.0b and CH4.0c added; the priority list for
  H6. *Needs:* every task above.

## H6: Exponential M2L on low-frequency levels (before H4 by default, D6)

**Gate:** the exponential M2L adopted where it wins, or kept opt-in (D8).

Its ticked lines were condensed at H6.G (2026-11-12, the user: "Condense the roadmap"); each
task's full line is in its record or report and its progress entry
(`docs/helmholtz/progress.md`), and in this file's history
(`git show 4b5b37f:docs/helmholtz/roadmap.md`).

- CH6.1 The §3.14 machinery generalised: six directions, per-level quadratures, merge and
  shift; errors within about 1.1× Rotation's. Split on 2026-11-03 into CH6.1a–e, and CH6.1f–h
  added (CH6.1e's question 3; CH6.1f split on 2026-11-09; CH6.1h by CH6.1g's sign-off 3).
- [x] **CH6.1a The quadratures.** Record: `docs/helmholtz/tasks/CH6.1a.md`. FMM3D's tables for
  iprec 1–3 with NIST's notice, our α counts by a Bessel bound to the corner; the kernel within
  1.50× and the chain within 1.18× the stated error on every domain.
- [x] **CH6.1b The generator.** Record: `docs/helmholtz/tasks/CH6.1b.md`.
  `tetraleaf_ref::helmholtz::plane_wave::generate`, the trusted path, bit for bit S4's.
- [x] **CH6.1c The pair chain.** Record: `docs/helmholtz/tasks/CH6.1c.md`. CONVENTIONS §3.15
  "Exponential M2L" (signed off 2026-11-03, as written); within 0.76× the stated error of RCR
  at resolving degrees.
- [x] **CH6.1d Merge and shift in the FMM.** Record: `docs/helmholtz/tasks/CH6.1d.md`.
  `HelmholtzM2l::PlaneWave` (opt-in); its pair path to 2.0e-16; deterministic, rank-invariant.
- [x] **CH6.1e The quadrature per level, measured.** Report:
  `tetraleaf-validate/results/helmholtz-ch6-1e.md`. iprec 2 at ε ≥ 10⁻⁶, within 1.070× Rotation's
  on 87 cases; signed off 2026-11-03 ("1–4 as recommended").
- [x] **CH6.1f The degree-matched quadrature on the pair chain.** Report:
  `tetraleaf-validate/results/helmholtz-ch6-1f.md`. The resolving degree recommended (candidate 4);
  signed off 2026-11-09 ("1–3 as recommended").
- [x] **CH6.1g The quadrature below 10⁻⁶ in the FMM.** Report:
  `tetraleaf-validate/results/helmholtz-ch6-1g.md`. iprec 3 at max(p_l, 28) and max(p_l, 32); errors
  0.002–0.80× Rotation's on 26 cases; signed off 2026-11-11 (D8 amended; CH6.1h added).
- [x] **CH6.1h The resolving degree on the M2L alone.** Report:
  `tetraleaf-validate/results/helmholtz-ch6-1h.md`. `PlaneWaveRaise::Rule` (`M2l` at 10⁻⁷, `Leaves`
  at 10⁻⁸); evaluation 0.43–0.83× and 0.31–0.71× Rotation's; D8 lifted at 10⁻⁷ (2026-11-11).
- CH6.2 Measured against Rotation, the table strategies and `hfmm3d`'s exponential M2L; D8
  proposed. Split from 2026-11-03 to 2026-11-08 into CH6.2a–h; CH6.2i added by CH6.2f's
  question 2.
- [x] **CH6.2a The waves buffer bounded.** Report: `tetraleaf-validate/results/helmholtz-ch6-2a.md`.
  Chunks of whole parents under a node budget, 8 GiB by default (signed off 2026-11-04);
  bit for bit at every bound.
- [x] **CH6.2b The M2L timed per level.** Report: `tetraleaf-validate/results/helmholtz-ch6-2b.md`.
  The M6 and locust: at 10⁻⁶ the exponential M2L the fastest on almost every level below the
  coarsest.
- [x] **CH6.2c CH6.2b's Kathleen runs.** Report: `tetraleaf-validate/results/helmholtz-ch6-2b.md`
  (§2, §4, §5). 0.24–0.61× Rotation's M2L at 10⁻⁶; level 2 slow at 1 × 40 (CH6.2f).
- [x] **CH6.2d Beside FMM3D's exponential M2L.** Report:
  `tetraleaf-validate/results/helmholtz-ch6-2d.md`. Per level FMM3D's over ours 0.44/0.89/1.11 at
  10⁻⁶ on Kathleen; W1 at kD = 500 22.4 s, our evaluation with the build apart
  (not reported at 10⁻⁶; 10.6–14.8 s on this case at 10⁻⁷ and 10⁻⁸, H6 §8), against 61.6 and
  43.2 s for FMM3D's whole call (review 2026-11-12, B1).
- [x] **CH6.2e The counts' corner.** Report: `tetraleaf-validate/results/helmholtz-ch6-2e.md`. The FMM
  held at reach 4.5; its adoption signed off 2026-11-07 and withdrawn by CH6.2g.
- [x] **CH6.2g The counts' reach adopted.** Report: `tetraleaf-validate/results/helmholtz-ch6-2g.md`.
  **Not adopted**: the worst pair at reach 4.5 errs up to 2·10⁴× the stated error; the corner
  kept (the user: "Keep the corner (Recommended)").
- [x] **CH6.2f The coarse levels' merge and shift.** Report:
  `tetraleaf-validate/results/helmholtz-ch6-2f.md`. `PlaneWaveSplit::Auto`, by child where parents
  leave threads idle; levels 2–3 0.38–0.88× Rotation's; signed off 2026-11-08.
- [x] **CH6.2h D8: the exponential M2L's level rule.** Report:
  `tetraleaf-validate/results/helmholtz-ch6-2h.md`. D8 signed off 2026-11-08 ("1–5 as
  recommended"): `Auto`'s default; the M2L 0.03–0.70× the previous `Auto`'s at 10⁻⁶.
- [x] **CH6.2i Laplace's plane-wave M2L on the coarse levels.** Report:
  `tetraleaf-validate/results/helmholtz-ch6-2i.md`. The split by child in Laplace's level call, bit
  for bit, D9 on three machines; signed off 2026-11-09 ("ok, 1–3 as recommended").
- [ ] **CH6.1i The rule's iprec 2 near Laplace at 10⁻⁶.** *Done when:* CH6.1e's precision at
  ε ≥ 10⁻⁶ (iprec 2 at the level's degree) re-checked on W1 and W4's clusters at 10⁵ points at kD and
  κD ≤ 1, where the FMM errs 1.107–1.156× Rotation's on both paths (CH2.1d2b's report §3.3; CH6.1e
  measured at most 1.070 on CH3.1c's cases), with the pair evidence and the FMM's (the H6 gate's §7);
  the rule kept with the ratio stated, or changed, for sign-off (Auto takes these waves by default, D8). Also (the H5 gate's second run, its triage, the user, 2026-12-08: "Accept all (Recommended)"; review 2026-12-08, A22): the form's worst box beside its ℓ2 (W1@16 500 + 3i, 10⁻⁸, AVX-512: 12.5 ε with the form off, 65.5 ε at ε_l), its level and class named by one `helmholtz_boxes --levels` run with the form off and on; the `form` tables gain the box ratio.
  *Needs:* CH6.1e. Added at CH2.1d2b (its question 3, signed off 2026-12-02: "Q1-3 as
  recommended"), off the priority list.
- [x] **H6.G Gate.** `/milestone-gate H6`. Report: `docs/helmholtz/gates/H6.md`. Closed
  2026-11-12 (the user: "Run first, then close (Recommended)", then all as recommended): the
  large cases at 10⁻⁷ and 10⁻⁸ verified (Kathleen job 633000: errors 0.45–0.84× Rotation's,
  the evaluation 0.27–0.65×); the proposal amended (C1–C8, its Appendix A); the priority list
  for H4; the roadmap condensed. *Needs:* every task above.

## H4: High-frequency levels

**Gate:** CH4.4 and CH4.5, the kD sweep and host performance against FMM3D.

The done lines are condensed at the H4 gate (2026-11-24); in full in `git show 4d28d41:docs/helmholtz/roadmap.md`;
CH4.8a, CH4.8b and H4.G condensed at its second run (2026-11-25), in full in `git show 03bc2bd:docs/helmholtz/roadmap.md`.

- [x] **CH4.0 The M2L rule's sparse-level term.** `Auto` batches a level by m̂ from the global
  tree; dense budget 8 GiB per node; CH3.2d's sweeps within 1.049 of the best. Report `tetraleaf-validate/results/helmholtz-ch4-0.md`.
  Signed off on #211 (2026-11-12): CH8.0 added, the residual CH4.0f's; §6.4 amended.
- [x] **CH4.0b The worst-box concentration.** The cause is placement (box corners, W1's tangent
  points); smooth densities within ε in ℓ2. Report `tetraleaf-validate/results/helmholtz-ch4-0b.md`. Signed off on #212: ε stays ℓ2,
  the box measure gated at 100 ε (§9.1 amended).
- [x] **CH4.0c The degree rule beyond its measured range.** W1 at kD = 1000 and the
  under-resolved W3 within ε, no correction. Report `tetraleaf-validate/results/helmholtz-ch4-0c.md`. Signed off on #214 (§3.5 amended
  in #215).
- CH4.0d The Helmholtz leaf size. Added on 2026-11-12 (the user: "Can you add leaf size tuning to
  the roadmap?"); split on 2026-11-13 into CH4.0d1–d3 (the user: "d1/d2/d3 (Recommended)").
- [x] **CH4.0d1 Empty boxes left out of the lists.** `PlanRules::empty_boxes`, on by default;
  evaluation 0.20–0.56 on sparse trees. Report `tetraleaf-validate/results/helmholtz-ch4-0d1.md`. Signed off on #216 (2026-11-13).
- [x] **CH4.0d1b The empty-box rule's build cost.** The plan built once on the octree's index
  (`Plan::with_rules_on`); build 0.80–1.03× the rule off's. Report `tetraleaf-validate/results/helmholtz-ch4-0d1b.md`.
- [x] **CH4.0d2 V pairs between leaves of few points as near pairs.** `VNear` per (parent,
  source), opt-in, its default with CH4.0d3. Report `tetraleaf-validate/results/helmholtz-ch4-0d2.md`. Signed off on #218.
- [x] **CH4.0d3 The leaf size and c_leaf.** W/X pairs as near pairs; leaf size, V/W/X rules and
  c_leaf 2 the defaults (0.41–0.83× build plus evaluation). Report `tetraleaf-validate/results/helmholtz-ch4-0d3.md`. Signed off on
  #219 (2026-11-14); D11 amended.
- [x] **CH4.0e The comparison under the default, and H4's expected gain.** CH3.6's matrix beside
  `hfmm3d`; H4 inside D1 bounded at 14–31 % of W1 at kD = 500. Report `tetraleaf-validate/results/helmholtz-ch4-0e.md`. Signed off on
  #220 (2026-11-16): H4 after CH4.0h and CH4.0i; block budget 512 MiB.
- [ ] **CH4.0f Batched's split across the matrix's rows.** Added on 2026-11-12 at CH4.0
  (report §4, §8): with CH4.0's split by blocks, Batched on levels of 64–5,000 boxes at 40–72
  threads is still 1.1–5× Rotation's level time (0.2–2 ms per level, up to 1.28× of the
  per-level best on ms-scale evaluations), because narrower blocks read each table for fewer
  columns. Split a block's column-kernel calls across the threads by rows of the n × n table
  (each thread a slice of the local's coefficients for every column), so that a level of few
  blocks keeps its columns per read; every element keeps its chain. *Done when:* the level call
  the pair chain bit for bit at every split and thread count; on CH6.2h's matrix at 1 × 40 and
  1 × 72 the levels of 64–5,000 boxes within 1.10 of Rotation's level time or Rotation's, the
  evaluation within 1.10 of the per-level best. It needs a row-slice entry point of
  `tetraleaf_simd::MatrixKernel` (Laplace's crate: constraint 1, bit for bit and D9 on the three
  machines). *Needs:* CH4.0. *Machines:* Kathleen, locust (the M6 with the user's go-ahead).
- [ ] **CH4.0g Empty boxes in Laplace's trees.** Added on 2026-11-13 at CH4.0c (the user, on
  #214: "Yes. Please."). Laplace's leaves come from the points alone, so an empty leaf is the
  empty sibling of a split box or a split of the 2:1 balance: probably rare on the uniform
  cube, probably common on the Plummer sphere, the Gaussian clusters and points on a surface
  (not counted). First count, without timing (the M6 needs no quiet gate): per tree and level
  the leaves and boxes without source or target points and the V, W and M2M pairs CH4.0d1's
  rule leaves out, on the cube, the Plummer sphere, the clusters and a sphere's surface at
  Phase 6 T11's default leaf sizes. Then, where the pairs drop noticeably, the rule under
  Laplace's `FmmBuilder` timed against the rule off. The V conversion is not for Laplace: its
  leaf size is tuned against P2P and the near rule already converts W and X. *Done when:*
  the counts reported; and either the rule proposed as Laplace's default with its gain per case
  (the output bit for bit, −0 and +0 equal, on host, device and P ranks; D9's benchmarks within
  noise or better on the M6, locust and Kathleen; the work cut's counts, the device tuner's
  pair buckets and Batched's columns per read checked), or the report shows it does not pay.
  *Needs:* CH4.0d1 (the rule). *Machines:* Kathleen, locust (the M6 with the user's go-ahead
  for timings). *Sign-off:* Laplace's default.
- [x] **CH4.0h The Helmholtz build by part, and parallel.** Report `tetraleaf-validate/results/helmholtz-ch4-0h.md`. Signed off on
  #221 (2026-11-16): CH4.0j on the list, CH4.0k off.
- [x] **CH4.0i The coarse RCR levels.** The Rotation M2L by pairs (`RcrSplit::Auto` by degree,
  the default). Report `tetraleaf-validate/results/helmholtz-ch4-0i.md`. Signed off on #222 (2026-11-16): CH4.0l off the list.
- [ ] **CH4.0l The RCR pair: a class's pairs at once, and vectorised chains.** Added on
  2026-11-16 at CH4.0i (report §3, §4): by pairs, level 2 of W1 at kD = 500 runs at 0.40–0.54
  of its own one core, each pair at p = 131 reading a 12 MB coaxial table and 12 MB of y-blocks
  from memory on every thread; and the pair itself is 1.8–2.4× S6's prototype on the same
  core, in latency-bound sum chains. Apply each coaxial row and each angle's blocks to all
  pairs of a class at once (each pair's chain unchanged, so bit for bit), then vectorise the
  chains (a new order of operations: `rcr` and `HelmholtzTables` in step, the Helmholtz
  outputs change in their last bits). *Done when:* level 2 at ≥ 70 % of linear against its
  one core on the node, or the report says why not; the pair against S6's on the same core;
  the FMM's errors within 1.1× of before and every bit identity between the RCR paths kept.
  Helmholtz only. *Needs:* CH4.0i. *Machines:* Kathleen, locust. Off the priority list
  (CH4.0i's question 3, the user, 2026-11-16, on #222): H4's diagonal form takes these levels'
  passing classes.
- [x] **CH4.0j The exponential M2L's tables within a level in parts.** Bit for bit; build part
  0.05–0.29 of CH4.0h's. Report `tetraleaf-validate/results/helmholtz-ch4-0j.md`. Signed off on #223 (2026-11-16): CH4.0k stays off.
- [ ] **CH4.0k The shared build steps on the node.** Added on 2026-11-16 at CH4.0h (report §3,
  §6): the plan with its rules (`Plan::with_rules_on`), the routes (`Points::route`) and the
  octree run serially in each rank: 2.0–2.4 s of W1 at kD = 500's build at one rank per node,
  2.8–3.8 s of W3 at kD = 100's (4·10⁶ points); several ranks split them by points. Time them
  by part, then thread what pays. Laplace's paths (`tetraleaf-plan`, `pipeline.rs`, `tetraleaf-octree`):
  constraint 1, its outputs bit for bit, D9's benchmarks on the M6, locust and Kathleen.
  Since CH4.0j also most of the build of CH3.6's cases under 1 s at one rank per node (the plan
  5–66 ms, the routes 13–24 ms, the octree 5–19 ms; CH4.0j's report §4).
  *Done when:* W1 at kD = 500's build at 1 × 40 and 1 × 72 at most half its one-core time, the
  output bit for bit; Laplace's builds no slower (D9). *Needs:* CH4.0h. *Machines:* Kathleen,
  locust (the M6 with the user's go-ahead). *Sign-off:* the Laplace change.
- CH4.1 Split on 2026-11-19 into CH4.1a (measure first, the H1 gate's question 5) and CH4.1b.
- [x] **CH4.1a The product conversions, measured.** An FFT about 1–2 % of a run. Report
  `tetraleaf-validate/results/helmholtz-ch4-1a.md`. Signed off on #234 (2026-11-19): H4 goes on with the product, the FFT stays item 11.
- [x] **CH4.1b The signature buffers and the level's scratch.** `diagonal::level`: buffers, the
  level driver, `scratch_shape` under the node budget. Report `tetraleaf-validate/results/helmholtz-ch4-1b.md`. Signed off on #236.
- CH4.2 Diagonal M2L per (level, class). Split on 2026-11-19 into CH4.2a and CH4.2b.
- [x] **CH4.2a The transfer functions per (level, class) and the pair.** `DiagonalM2l` in
  tetraleaf-tables. Record `docs/helmholtz/tasks/CH4.2a.md`. Signed off on #237 (2026-11-20).
- CH4.2b The diagonal M2L in the operator. Split on 2026-11-20 into CH4.2b1 and CH4.2b2.
- [x] **CH4.2b1 The diagonal M2L in the operator: the level call and the rule.**
  `HelmholtzDiagonal`, opt-in; the whole-level fallback. Record `docs/helmholtz/tasks/CH4.2b1.md`.
  Signed off on #238.
- [x] **CH4.2b2 The diagonal M2L on W1, measured.** Errors 1.000× Rotation's. Report
  `tetraleaf-validate/results/helmholtz-ch4-2b2.md`. Signed off on #239 (2026-11-20): CH4.2c before CH4.3, CH4.2d off the list.
- CH4.2c The transfer functions interpolated, and built in parts. Added at CH4.2b2; split on
  2026-11-20 into CH4.2c1 and CH4.2c2.
- [x] **CH4.2c1 The transfer functions interpolated, and built by ring.** Record
  `docs/helmholtz/tasks/CH4.2c1.md`. Signed off on #240.
- [x] **CH4.2c2 The interpolated build in the operator, and W1's tables timed.** Tables 4–6×
  faster. Report `tetraleaf-validate/results/helmholtz-ch4-2c2.md`. Signed off on #241: `Interpolated` the default build.
- [ ] **CH4.2d Dispatched kernels for the diagonal pair and the conversions.** (Added at
  CH4.2b2, its question 3, signed off 2026-11-20; off the list, kept off at CH4.5, its question 2, signed off 2026-11-24.) *Done when:*
  the pair and the conversions' column kernel on `tetraleaf-simd`'s ISAs, bit for bit or within
  rounding of the scalar path as the crate's rules say (constraint 1); the diagonal levels'
  call timed against CH4.2b2's (pairs 50–80 %, conversions 24–49 % of its thread time).
  *Needs:* CH4.2b2. *Machines:* Kathleen, locust.
- CH4.3 The per-(level, class) rule, calibrated. Split on 2026-11-20 into CH4.3a–CH4.3e.
- [x] **CH4.3a The bound's constants in the full FMM.** C_T (0.15 direct, 0.23 interpolated) and
  θ = 1/2 hold, margin 16 at 10⁻⁸. Report `tetraleaf-validate/results/helmholtz-ch4-3a.md`. Signed off on #242 (2026-11-20).
- CH4.3b The time rule, and the diagonal form by default. Split on 2026-11-20 into CH4.3b1 and
  CH4.3b2 (CH4.3b2a–d).
- [x] **CH4.3b1 The time rule per level, built and calibrated.** `HelmholtzDiagonal::Auto`
  (opt-in), `DiagonalCosts` per machine class; none below k a 2.8. Report `tetraleaf-validate/results/helmholtz-ch4-3b1.md`. Signed
  off on #243.
- CH4.3b2 The diagonal form by default. Split on 2026-11-20 into CH4.3b2a–d.
- [x] **CH4.3b2a The time rule at matched accuracy.** A level with waves keeps p_w and the waves
  unless the form beats them. Report `tetraleaf-validate/results/helmholtz-ch4-3b2a.md`. Signed off on #244 (2026-11-21).
- [x] **CH4.3b2b The V rule on the form's levels, and the defaults' errors at 10⁻⁶.**
  `VAfterPlan` opt-in. Report `tetraleaf-validate/results/helmholtz-ch4-3b2b.md`. Signed off on #245: CH4.3b2d added.
- [x] **CH4.3b2d The waves' V crossover on raised levels, in one plan.** `VRaisedPrice::PerBox`
  the default. Report `tetraleaf-validate/results/helmholtz-ch4-3b2d.md`. Signed off on #247 (2026-11-21).
- [x] **CH4.3b2c The diagonal form by default.** `Auto` the builder's default; errors
  0.991–1.034×, evaluation 0.37–0.99×. Report `tetraleaf-validate/results/helmholtz-ch4-3b2c.md`. Signed off on #251 (2026-11-22): D8
  amended (§5.3, §6.4), CH4.3f added off the list, CH8.0's Also.
- CH4.3c The high-frequency degrees refit, and C₀ at large degrees. Split on 2026-11-21 into
  CH4.3c1 and CH4.3c2 (CH4.3c3 added at CH4.3c2).
- [x] **CH4.3c1 C₀ at large degrees, against a double-double reference.** C₀ = 200 confirmed to
  p = 251. Report `tetraleaf-validate/results/helmholtz-ch4-3c1.md`. Signed off on #246 (2026-11-21).
- [x] **CH4.3c2 The high-frequency degrees refit.** 4–10 degrees lower at 10⁻³. Report
  `tetraleaf-validate/results/helmholtz-ch4-3c2.md`. Signed off on #249: the refit the default, §3.5 amended, CH4.3c3 added.
- [x] **CH4.3c3 The constant density in the calibration.** Refit under a cap of 0.82, every case
  within 0.65 ε. Report `tetraleaf-validate/results/helmholtz-ch4-3c3.md`. Signed off on #254 (2026-11-22): the default, §3.5 amended.
- CH4.3d The transfer function's length. Split on 2026-11-22 into CH4.3d1 and CH4.3d2.
- [x] **CH4.3d1 The transfer function's length, per pair.** No length rule reaches the 0–16 %.
  Report `tetraleaf-validate/results/helmholtz-ch4-3d1.md`. Signed off on #252: 2P − 2 kept, §3.6 amended, review M8 closed.
- [x] **CH4.3d2 The shorter transfer function in the FMM.** Closed unrun by CH4.3d1's sign-off
  (#252, 2026-11-22).
- [x] **CH4.3e c_leaf re-decided with the rule.** c_leaf 4 the default (0.874× and 0.790× c_leaf
  2's, from the under-resolved W3). Report `tetraleaf-validate/results/helmholtz-ch4-3e.md`. Signed off on #253: D11, §3.7, §5.1, §5.7
  amended.
- [ ] **CH4.3f The time rule's costs at many ranks per node.** (Added at CH4.3b2c, its question
  4, signed off 2026-11-22; off the list, kept off at CH4.5, its question 3, signed off 2026-11-24.) *Done when:* the waves' cost per box at one rank per
  core on W3's dense levels explained (Kathleen 40 × 1, W3 at kD = 500, 10⁻⁸, level 4: 20.5 s
  against 2.5 s at 1 × 40, the form 2.6 s; CH4.3b2c's report §8) and the time rule's costs fitted per
  ranks per node (or read from the rank's share), the dense-level misses at one rank per node (3.5 %
  and 2.2 % of the levels' time, its §5) refitted or closed, verified as CH4.3b2a on Kathleen and
  locust at 1 × N and N × 1. Also (the H4 gate's triage, the user on #258, 2026-11-24: "Accept all (Recommended)"; review
  2026-11-24, B12): first Kathleen's drift within a launch diagnosed (CH4.3b2c §6: the same
  setting 1.09–1.20× slower the second time; an `off, off` launch, `numastat`, 2 × 20 against
  1 × 40), before constants are fitted again. *Needs:* CH4.3b2c. *Machines:* Kathleen, locust.
- CH4.4 kD sweep, with the FMM3D gate. Split on 2026-11-22 into CH4.4a and CH4.4b.
- [x] **CH4.4a The kD sweep beside FMM3D.** Within ε on W1 to kD = 1000, W2 to 500, W3 to 200
  (at most 0.76 ε); one box at 114.7 ε beyond D1. Report `tetraleaf-validate/results/helmholtz-ch4-4a.md`. Signed off on #255.
- [x] **CH4.4b The crosscheck mapped to levels and classes.** No error at a class boundary; the
  100 ε bound gated within D1. Report `tetraleaf-validate/results/helmholtz-ch4-4b.md`. Signed off on #256: §9.1 amended.
- [x] **CH4.5 Host performance against FMM3D at matched accuracy.** 0.13–0.18× FMM3D's call for
  N ≥ 10⁶ at the best split, at matched accuracy under CH4.3c3's rule (the default 1.01–1.02× its
  cost, CH4.8b §3; R10 of the H4 gate's second run), its faster variant (`default` alone on the plane wave at kD = 500 and
  the eight constant-density cases, CH4.4a's runs; review 2026-11-24, B11). Report `tetraleaf-validate/results/helmholtz-ch4-5.md`.
  Signed off on #257 (2026-11-24): CH4.2d, CH4.3f off the list, CH4.7 added.
- [ ] **CH4.7 The form choice prices the tables' build for small trees.** (Added at CH4.5, its
  question 4, signed off 2026-11-24; off the list.) *Done when:* the time rule (or the leaf rule) weighs the build of
  Batched's matrices and the diagonal tables against the evaluation where one solve is the use, so
  that the six Kathleen rows they explain (CH4.5 §3.4: W1 and W2 at kD = 30 and W3 at kD = 10, both
  densities, 10⁻³; Batched at p = 11, 15–101 ms of the build) are not slower than FMM3D's call,
  verified on CH4.5's small cases on Kathleen and locust with the large cases unchanged. Also (the
  H4 gate's triage, the user on #258, 2026-11-24: "Accept all (Recommended)"; review 2026-11-24, A9, A10): a density-aware leaf rule
  weighed beside c_leaf (the width cap only on boxes above a point count, the P2P phase contract
  the hard cap), since c_leaf 4's gain is the under-resolved W3's alone (CH4.3e: 0.995 and 1.000
  without it); the time rule's choices scored per level on cases outside its fit (W2; the M6
  with the user's go-ahead). Also (the H4 gate's second run, the user on #262, 2026-11-25: "Accept all (Recommended)"; review 2026-11-25, A11): 128 against 256 points per
  leaf on NEON after H4 (CH4.0d3 chose 128 at ε ≥ 10⁻⁷ for the evaluation alone; at 1 × 72 W1 at
  kD = 1000 builds in 13.4–14.0 s at 128 against 7.6 s at 256, CH4.5 §5): W1 and W2 at kD = 250–1000
  on locust at 1 × 72 and 4 × 18, the build and the evaluation apart. Also (from CH4.6a2, its report
  §5–§6): the levels the time rule keeps on the waves where the form runs faster under either φ
  step, Kathleen's W3 at kD = 500, 10⁻⁸, level 4 (0.87× with the product) and locust's W1 at
  kD = 200, 10⁻⁷, level 4 (0.61×), W1 at kD = 500, 10⁻⁸, level 5 (0.91×) and W3 at kD = 200, 10⁻⁸,
  level 3 (0.88×), in that scoring. *Needs:* CH4.5. *Machines:* Kathleen, locust.
- CH4.6a The optional rustfft back end of the φ step. Added at CH0.9 (D7; the user on #264,
  2026-11-26: "Q1-3 as recommended"; proposal §6.7, §10). Split on 2026-11-26 into CH4.6a1–a3,
  measuring before the second grid is built (the user: "Split a1/a2/a3 (Recommended)"); rustfft
  pinned `=6.4.1` (the user, 2026-11-26: "Exact =6.4.1 (Recommended)").
- [x] **CH4.6a1 The trait and rustfft on the product's grid.** `HelmholtzPhiStep::RustFft` behind
  `tetraleaf-exec`'s feature `rustfft`: ≤ 5.1 u from the product per conversion (p ≤ 245); in the FMM
  the form's own 1 u sensitivity, errors 1.0000×; fingerprints agreed over the ranks; CI
  `run-tests-rustfft`. Record `docs/helmholtz/tasks/CH4.6a1.md`. That reading of §10's
  "round-off" signed off 2026-11-26 (the user on #265: "I accept PR Question 1").
- [x] **CH4.6a2 The time per level against the product, both grids priced.** rustfft's conversions
  0.23–0.71× the product's, the diagonal levels 0.60–0.95×, the evaluation 0.89–0.95× (Kathleen,
  1 × 40) and 0.91–0.99× (locust, 1 × 72), errors 0.993–1.000×; the smooth grid 1.000–1.005× per
  evaluation; the time rule's costs need no FFT variant; the harness's `--phi-step`. Report
  `tetraleaf-validate/results/helmholtz-ch4-6a2.md`, record `docs/helmholtz/tasks/CH4.6a2.md`. The M6
  skipped (the user, 2026-11-26: "Skip the M6"). Signed off on #266 (2026-11-26, the user: "Q1-3 as
  recommended"): the product's grid kept and CH4.6a3 closed unrun; no FFT costs; the acceptance
  without the M6; proposal §6.7, §10 and D7 amended.
- [x] **CH4.6a3 The smooth grid, chosen per level by its time.** Closed unrun by CH4.6a2's sign-off
  (#266, 2026-11-26: "Q1-3 as recommended"): the smooth grid priced at 1.000–1.005× of an
  evaluation on Kathleen and locust; rustfft stays on the product's grid.
- [ ] **CH4.6b The optional FFTW back end of the φ step.** CH4.6 until CH0.9; off the priority list
  since then (D7). *Done when:* against the product to round-off; per-box plans with bits the same
  across batch positions, sizes and threads, and fingerprints all-gathered; off by default, a default
  build linking no FFTW, cargo-deny, a CI job with the feature; the GPL warning in the crate
  documentation, the README, the builder option and `Cargo.toml`. *Needs:* CH4.1b, CH0.9,
  D7, CH4.6a1 (the trait). Also (the plan to H9.G, 2026-12-12, decision 5): CHR.3's wrapper is this task's, in
  `tetraleaf-exec` behind `fftw = ["rlst/fftw_system"]`: one plan per (level, N_φ), interleaved per-box scratch,
  `Rigor::Estimate`, ranks with differing fingerprints both on the product; the CI job with `pkg-config`, the FFTW
  version report and cargo-deny's entry for fftw-sys.
- [x] **CH4.8a The constant density on W2: the error mapped and a remedy chosen.** The degree rule's
  truncation on W2's deep tree against a face; `h1` (one degree after the cap) chosen. Report
  `tetraleaf-validate/results/helmholtz-ch4-8a.md`. Added at the H4 gate (M15). Signed off on #260 (2026-11-24).
- [x] **CH4.8b The constant density on W2: the remedy as the default.** `DegreeRule::margin` the default
  (§3.5 amended); W1–W3's constant density within 0.67 ε and 76.3 ε at all six ε, 1.01–1.02× the time.
  Report `tetraleaf-validate/results/helmholtz-ch4-8b.md`. Signed off on #261 (2026-11-25).
- CH4.9 The Helmholtz leaf expansions by SIMD kernels. Added on 2026-11-26 after CH4.6a2 (the user:
  "Yes. Add P2M and L2P to the priority list as tasks"; item 14 of the priority list; no proposal §10
  entry, so the acceptance is the *Done when* below with constraint 1). Measured on Kathleen (job
  673083, 1 × 40, the defaults, `helmholtz_accuracy --levels` with P2M, M2M, L2L and L2P per level,
  outputs `~/projects/fmm-archive/kathleen/runs/explore-kinds/`): P2M + L2P 13–31 % of an
  evaluation on W1 at kD = 250–1000 and W3 at kD = 500 (largest at 10⁻⁸ and at kD = 250; L2P the
  larger, 1.58 s of W1 at kD = 1000's 15.2 s on the finest level), where they run one scalar
  `tetraleaf_ref::helmholtz::leaf` call per point (`Densities::{p2m, l2p}`).
- CH4.9a P2M by a SIMD kernel. Split on 2026-11-26 into CH4.9a1 and CH4.9a2, measuring before the
  kernel is built (the user: "Split a1/a2 (Recommended)"): on Kathleen the reference took about
  10 ns per term for P2M and 24 ns for L2P with gradients (W1 at kD = 1000, p = 17), so most of a
  point's time is setup (the radial recursion, the harmonics, the exponential), and the kernel's
  shape is not yet known. The original *Done when*, with the table first: `helmholtz_accuracy
  --levels` prints P2M, M2M, L2L and L2P per level; a P2M kernel vectorised over a leaf's points on
  the P2P's ISAs, for real and complex k, real and complex charges and m vectors, run by the
  operator's `P2pChoice` (`Reference` the per-point reference calls), within a contract per leaf
  against `tetraleaf_ref::helmholtz::leaf::p2m` in f64 and f32, a leaf's bits the same at every
  thread count and on P ranks the one-rank FMM's, the FMM's errors within 1.01× the reference
  path's, P2M's time per level on Kathleen and locust (the M6 with the user's go-ahead); constraint
  1; Yukawa's `p2m_yukawa` an Also for H2.
- [x] **CH4.9a1 Where a point's P2M and L2P time goes, and the per-level table.** The harmonics take
  44–81 % of a leaf point's P2M (f64, p ≥ 12, medians over k̂) and 58–84 % of L2P with gradients,
  the sum 4–10 %, on Kathleen and locust; `helmholtz_accuracy --levels`' per-level kinds and the `helmholtz_leaf`
  example. Report `tetraleaf-validate/results/helmholtz-ch4-9a1.md`, record
  `docs/helmholtz/tasks/CH4.9a1.md`. Questions 1–2 signed off 2026-11-27 (the user on #267: "Q1-2
  as recommended"): CH4.9a2's kernel restructured safe Rust first, the leaf harmonics built with
  P2M in CH4.9a2 and reused by CH4.9b.
- CH4.9a2 P2M by the kernel chosen. Split on 2026-11-27 into CH4.9a2a and CH4.9a2b (the skill's size
  rule: a new routine in `tetraleaf-math`, a kernel in `tetraleaf-tables`, its dispatch in
  `tetraleaf-exec` and runs on two machines, more than one reviewable PR). The *Done when* before the
  split: CH4.9a's *Done when* less the table, the kernel as signed off at CH4.9a1 (its questions 1–2;
  the user on #267, 2026-11-27: "Q1-2 as recommended"): a restructured kernel in safe Rust, not an
  ISA kernel first, with (1) the leaf harmonics from coefficients tabulated once per degree, a
  routine shared with L2P beside `tetraleaf_math::orthonormal::harmonics` (or in
  `tetraleaf-tables::helmholtz`), tested against it per point within a contract over the leaf
  frame's directions, the poles included; (2) the radial functions in real arithmetic for real k
  (complex k keeps the reference's path); (3) a leaf's points batched, the sum written to vectorise
  over points without `unsafe`; no `tetraleaf-simd` change (constraint 1), and an ISA kernel only if
  the measured time stays far from the sum's (then a question in the PR). Also (from CH4.9a1): in
  f32 at p = 41–45 the reference ran 1.37–1.40× f64's time on Kathleen as the median over k̂, up to
  1.75× at k̂ = 2–4 (likely subnormal values on x86, untested); the f32 kernel avoids or reports it.
- [x] **CH4.9a2a The leaf harmonics and the real radial functions, batched over points.**
  `LeafHarmonics` within 1.02 (n + 1)² u √((2n + 1)/(4π)) per term of `harmonics`, `bessel_j_real` its
  bits in f64 (f32 flushes under-range values); on one core the harmonics 0.06–0.09× and the radial functions 0.13–0.24× the reference's, P2M
  projected at 0.14–0.23× (f64), Kathleen's f32 slowdown gone. Report
  `tetraleaf-validate/results/helmholtz-ch4-9a2a.md`, record `docs/helmholtz/tasks/CH4.9a2a.md`.
  Question 1 signed off 2026-11-27 (the user on #268: "Q1 as recommended"): CH4.9a2b's kernel on
  these routines, the FMM's errors in CH4.9a2b confirming them.
- [x] **CH4.9a2b P2M by the kernel.** `tetraleaf_tables::helmholtz::leaf::LeafP2m` (16 points per
  batch on CH4.9a2a's routines, safe Rust) under every ISA, the reference under `Reference` or
  `reference_leaves`; within C = 10 of its contract per coefficient (about 1 measured, f64 and f32), the
  FMM's errors 0.993–1.000× the reference path's (W1's and W2's constant density included); P2M per run
  0.25–0.31× on Kathleen and 0.15–0.27× on locust, now 0.6–2.4 % of an evaluation. Report
  `tetraleaf-validate/results/helmholtz-ch4-9a2b.md`, record `docs/helmholtz/tasks/CH4.9a2b.md`.
  Question 1 signed off 2026-11-27 (the user on #269: "Q1 as recommended"): no ISA kernel for P2M
  now, the ISA question carried to CH4.9b.
- CH4.9b L2P with gradients by a SIMD kernel. Split on 2026-11-27 into CH4.9b1 and CH4.9b2 (the
  skill's size rule, as CH4.9a2: routines in `tetraleaf-math`, a kernel in `tetraleaf-tables`, its
  dispatch in `tetraleaf-exec` and runs on two machines). The *Done when* before the split: as CH4.9a
  for L2P, potentials and gradients, against `tetraleaf_ref::helmholtz::leaf::l2p`, reusing CH4.9a2's
  leaf harmonics and radial functions and adding their derivatives (CH4.9a1's question 2); the
  evaluation's time under the defaults before and after CH4.9a–b on CH4.6a2's cases. Also (from
  CH4.9a2b, its question 1, signed off 2026-11-27, the user on #269: "Q1 as recommended"): the ISA
  question carried here. The workspace builds for each architecture's baseline (SSE2, NEON: two f64
  lanes), on which P2M's batched sum, with a lane reduction per term, was no faster than the scalar
  sum on Kathleen (0.96–1.23×, report §5); L2P sums over terms per target, with no reduction across
  lanes, so measure its sum against its floor on both machines and, if it stays far from it on x86,
  decide one ISA kernel for both sums. Also (from CH4.9a2b): the f32 kernel's sum only 0.88× its f64
  sum on Kathleen at p = 45 (subnormal products possible, not diagnosed); reuse `reference_leaves`
  for L2P's reference path.
- [x] **CH4.9b1 The leaf harmonics' derivatives and the real radial derivatives, batched over
  points.** `LeafHarmonics::derivative_columns` (∂θ and Q̄/sin θ by a second column, within
  0.87 (n + 1)³ u √((2n + 1)/(4π)) of `harmonics_derivatives`), `bessel_j_real_derivatives` (`bessel_j`'s
  bits in f64); L2P with gradients projected at 0.17–0.23× per point on locust and 0.24–0.27× on
  Kathleen (f64, medians), the sum then 37–62 % and 49–73 % of it; `LeafHarmonics`' directions
  rescaled next to the z-axis. Report
  `tetraleaf-validate/results/helmholtz-ch4-9b1.md`, record `docs/helmholtz/tasks/CH4.9b1.md`.
- [x] **CH4.9b2 L2P with gradients by the kernel.** `tetraleaf_tables::helmholtz::leaf::LeafL2p` (16 targets
  per batch on CH4.9b1's routines, safe Rust, no lane reduction) under every ISA, the reference under
  `Reference` or `reference_leaves`. It stays within C = 10 of its contract per target (1.9 measured),
  and the FMM's errors are 0.993–1.000× the reference's, W1's and W2's constant density included.
  L2P per run takes 0.19–0.23× (Kathleen) and 0.17–0.27× (locust); the evaluation is 0.77–0.94× and
  0.82–0.94× of the one before CH4.9a–b. The ISA question: the sum is within 2–3× of the baseline's
  peak, and an AVX-512 kernel would save at most 2.9 % of an evaluation; no ISA kernel, the question
  closed (question 1, signed off 2026-11-28, the user on #272: "Q1 as recommended"). Report
  `tetraleaf-validate/results/helmholtz-ch4-9b2.md`, record `docs/helmholtz/tasks/CH4.9b2.md`.
- [ ] **CH4.9c Laplace's P2M and L2P by SIMD kernels.** Added on 2026-11-26 (the user: "Please add it
  to the roadmap"); off the priority list. A Laplace task: constraint 1 binds in full. Measured on
  Kathleen (job 673084, the cube at N = 10⁷, f64, the library's defaults, gradients, `scaling --kinds`
  at 1 × 40 and 40 × 1; outputs `~/projects/fmm-archive/kathleen/runs/laplace-kinds/`): P2M + L2P
  19 % of the compute at p = 3, 34–35 % at p = 8, 39–42 % at p = 12 and 36–40 % at p = 18, 1.4–7.1×
  the P2P from p = 8 on, L2P 1.5–2.3× P2M; they run `tetraleaf_ref::leaf::{p2m_many, l2p_many}`
  per point (`LaplaceOperator::{p2m, l2p}`). *Done when:* P2M (charges and dipoles) and L2P (with
  gradients) kernels in `tetraleaf-simd` on the P2P's ISAs, vectorised over a leaf's points and
  sharing CH4.9a–b's design where it fits, run under `P2pChoice` (`Reference` the per-point calls,
  the trusted path); within a contract per leaf against `tetraleaf_ref::leaf` in f64 and f32; the
  FMM's errors within the C3.2 and C3.3 gates; every bit-identity check of `mpi_exec`,
  `invariance` and `multi_rank` (threads, overlap, ranks, several vectors) holding for the new
  kernel; Laplace's outputs on `Reference` unchanged bit for bit; on the default kernel new bits
  only with the user's sign-off (constraint 1), and the Laplace fixtures kept; the device path
  unchanged; D9's benchmarks before and after on the M6 (with the user's go-ahead), locust and
  Kathleen. *Needs:* CH4.9b (the design shared). *Machines:* Kathleen, locust, the M6.
- [x] **H4.G Gate.** `/milestone-gate H4`. Report `docs/helmholtz/gates/H4.md`, reviews
  `docs/reviews/2026-11-24-H4.md` and `docs/reviews/2026-11-25-H4.md`. The first run (#258, 2026-11-24)
  kept H4 open for CH4.8; the second (#262, 2026-11-25) found the condition met on both machine
  classes' trees and on W1–W4 with the constant density (locust and Kathleen job 672715). Signed off on
  #262 (the user, 2026-11-25: "Close H4 now (Recommended)", corrections R7–R11 and the triage "Accept
  all (Recommended)", the list "CHA.10a, then FFT, H2, H5 (Recommended)"). Closed with CH4.0f, CH4.0g,
  CH4.0k, CH4.0l, CH4.2d, CH4.3f, CH4.6 and CH4.7 open (the first run's R1, the user, 2026-11-24).

## H5: Complex wavenumber

**Gate:** CH5.3, complex k against FMM3D.

The done lines were condensed at the H5 gate (2026-12-07); each task's full line is in its record or report and
its progress entry (`docs/helmholtz/progress.md`), and in this file's history (`git show 4c1d3422:docs/helmholtz/roadmap.md`);
CH5.4–H5.G were condensed at the gate's second run (2026-12-08), in full in `git show 3b4a1554:docs/helmholtz/roadmap.md`.

- [x] **CH5.1 Classifier and pruning for Im k > 0.** Done with CH5.1a–c (split on 2026-12-04). Records:
  `docs/helmholtz/tasks/CH5.1a.md`, `CH5.1b.md`, `CH5.1c1.md`, `CH5.1c2.md`.
- [x] **CH5.1a The pruning and the regimes for Im k > 0.** Report: `tetraleaf-validate/results/helmholtz-ch5-1a.md`.
  Complex k pruned by §5.5's test at κ = Im k by default, the regimes D, L, H reported; the constant density's
  misses at Re kD ≥ 100, Im kD ≥ 10 left to CH5.1b.
- [x] **CH5.1b The degree term under damping for complex k.** Report: `tetraleaf-validate/results/helmholtz-ch5-1b.md`.
  `CH5_1B_COMPLEX` (c = 12, c₂ = 0.10, cap 100; the waves at its ε_l) the default, within target in 1,980 runs on
  three classes; signed off 2026-12-05, "Sign off Q1–4, then merge (Recommended)"; §3.5, §5.6 amended.
- [x] **CH5.1c The bound's damping factor in the input-relative measure.** Done as CH5.1c1 and CH5.1c2.
- [x] **CH5.1c1 The damping factor's fit per pair in the input-relative measure.** Report:
  `tetraleaf-validate/results/helmholtz-ch5-1c1.md`. The radii's factor e^{Im(k) 2a} fits per pair; signed off
  2026-12-05, "Q1-4 as rexommended": within 2E read as 2 c E_d (c = 1.25), §3.6 amended.
- [x] **CH5.1c2 The damping factor in the FMM, and the sign-off.** Report:
  `tetraleaf-validate/results/helmholtz-ch5-1c2.md`. The FMM refuted the radii's factor (1.58 ε on every class); S6's
  stays the default, `DampingFactor` an f64 option; signed off 2026-12-05, "Q1-4 as recommended"; §3.6, §9.1 amended.
- [x] **CH5.2 Damping-dependent truncation and bound.** Report `tetraleaf-validate/results/helmholtz-ch5-2.md`. The
  defaults within target on every weakly damped case of its grid (worst 0.733 ε, box 65.5 ε), no rule changed;
  signed off 2026-12-06, "Q1-3 as recommended"; §5.6 amended.
- [x] **CH5.3 Gate: complex k against FMM3D.** Report `tetraleaf-validate/results/helmholtz-ch5-3.md`. Ours within ε
  in all 240 runs (0.733 ε, worst box 86.3 ε); FMM3D within 2× eps in R12's region on random charges, its ∇φ missing
  on the constant density; signed off 2026-12-06, "Q1-3 as recommended"; R12, §9.1, §9.2 amended.
- [x] **CH5.4 Complex k's degree term by the field's norm.** Done in CH5.4a, CH5.4b1 and CH5.4b2 (2026-12-08); added at
  the H5 gate's first run (M28, M29, B26). Records: `docs/helmholtz/tasks/CH5.4a.md`, `CH5.4b1.md`, `CH5.4b2.md`.
- [x] **CH5.4a The need over the window, and the term's form.** Report `tetraleaf-validate/results/helmholtz-ch5-4a.md`.
  The need follows min(e^{Im kD}, |k|D/2); the opt-in `FieldNorm` × 1.5 within target on 960 window runs; signed off
  2026-12-07, "Q1–3 as recommended" (CH5.4b's candidate, the default unchanged).
- [x] **CH5.4b The term's verification and the default.** Done in CH5.4b1 and CH5.4b2 (split on 2026-12-07, the user:
  "Split: b1 form, b2 verify (Recommended)").
- [x] **CH5.4b1 The diagonal form at the level's tolerance, and the term's constants again.** Report
  `tetraleaf-validate/results/helmholtz-ch5-4b1.md`. `DiagonalTolerance::Level` (the form at ε_l) and the model
  (s = 2/√3, n = 1/√3) within target on 960 window runs; signed off 2026-12-07, "Q1-3 as recommended".
- [x] **CH5.4b2 The term's verification and the default.** Report `tetraleaf-validate/results/helmholtz-ch5-4b2.md`.
  `CH5_4B_COMPLEX` with the form at ε_l the default, within target on AVX-512, AVX2 and NEON, 1.00–1.10× the cost;
  signed off 2026-12-08, "Q1-3 as recommended"; proposal §3.5, §3.6, §5.6 amended.
- [x] **CH5.5 Complex k's f64 range on the diagonal form's levels.** Report `tetraleaf-validate/results/helmholtz-ch5-5.md`.
  The G1 NaN (e^{ik̂|t|} underflow in `tetraleaf_ref`'s bound and transfer series) fixed from Im k̂|t| = 600, bits
  unchanged below, such classes on RCR; signed off 2026-12-08, "Q1-2 as recommended"; §3.5, §3.6, §5.6 amended.
- [x] **H5.G Gate.** Report `docs/helmholtz/gates/H5.md` (first run 2026-12-06, #309, H5 kept open for CH5.4 and
  CH5.5; second run §0, 2026-12-08), reviews `docs/reviews/2026-12-06-H5.md`, `2026-12-08-H5.md`. Closed 2026-12-08
  (the user: "Close H5 (Recommended)", "Accept all (Recommended)", "CHA.15 pin+checks first (Recommended)", "Yes,
  separate PR (Recommended)"): corrections C6, C7 (proposal Appendix A), the triage, CHA.15 as item 19.

## H7: Device path

**Gate:** CH7.6, the device path against FMM3D at matched accuracy.

- [x] **CH7.1 Rotation and translation kernels on complex planes.** Done with CH7.1a–c (2026-12-15). Real coaxial steps of
  M2M and L2L, the complex (S|R) step of the M2L, the stacked GEMM where Dense applies.
  *Done when:* device output within the host's error. Also (CH7.3a's plan, 2026-12-14): with M2M and L2L on the device
  the expansions become resident there, and the exchanges of several ranks (the ghost multipoles, the coarse blocks,
  CH8.6's `Global` locals) are mirrored on the device (Laplace's Phase 5 T8) or the device refuses several ranks,
  decided at its plan; until then CH7.3d's calls move the host stores' regions. Also (CH7.2c, 2026-12-14): the kernels' compile time on the first
  device run stated per backend and degree (CH7.2's note: a compile per degree, Helmholtz a degree per level; P2P's
  variants have no degree, CH7.2c's record). Also (review 2026-11-12, M9): in
  f32 the stored low-frequency quantities carry 1/(2n + 1)!!, about 10⁻⁴¹ at n = 30, below
  f32's normal range, and the raised degrees are 28 and 32; the degrees f32 supports
  stated and refused beyond; CH2.3b's probe: the RCR tables in f32 (the f64 tables rounded, not
  checked after the rounding) overflow silently from M2L degree 18 on level 2 (2q = 36), at
  k̂₂ = 10⁻⁶i, 0.01i and 0.3, and `tetraleaf-exec`'s
  `plane_wave::auto_waves_by_the_machine_class_and_the_damping` builds such an f32 operator (degree
  22, never applied): refuse it before the build, as CH2.3b's `range` refuses f64's. Also (CH2.3b,
  #284's question 1, the user, 2026-11-29: "Q1 as recommended"): §3.15 "Precision and range" states
  the f64 limits of CH2.3b's record (its wording in #284) with this task's version bump (moved to CH9.0a by the plan to H9.G, 2026-12-12). Also (the H4 gate's triage, the user on #258, 2026-11-24: "Accept all (Recommended)"; review
  2026-11-24, L9): new kernels in the single-body `#[comptime]` form of
  `tetraleaf_kernels::plane_wave`, not per-layout pairs. Also (the H5 gate's triage, the user, 2026-12-07: "Accept all (Recommended)"; review 2026-12-06, M30 and
  risk 1): the f32 identity tests do not take the `Far` placement at 2E (up to 2.3 E in f64, CH5.1c1 §3); f32 on
  complex k under the complex-k term, whose ε_l reaches ε/250 at kD = 500 (corrected at the H5 gate's second run, the user, 2026-12-08: "Accept all (Recommended)"; review 2026-12-08, M34 and risk 1: under `DiagonalTolerance::Level` a damped level with ε_l < 10⁻⁴ takes no form in f32, so D3's f32 form on complex k is void beyond Im kD ≈ 1). Also (the plan to H9.G, 2026-12-12, decisions 7 and 11): f64 only, on CUDA and the CPU runtime, on CH7.2's skeleton; a Helmholtz device operator in f32 or on Metal is refused before the build, and the f32 items above (M9's degrees, the f32 RCR tables beyond that refusal, M30, M34) are CH7.7's; §3.15 "Precision and range" goes into CH9.0a's version bump, the one CONVENTIONS change of the plan; correctness against the host here, the kernels' times in CH7.6. *Needs:* CH3.1, D3, CH7.2. *Machines:* locust.
  Split on 2026-12-15 into CH7.1a–c (its plan, `docs/helmholtz/tasks/CH7.1a.md`; the user: "a, b; c after CH7.4"); CH7.1
  is done when all three are, and CH7.4 and CH7.5d need CH7.1b. Decided at the plan (the user, 2026-12-15: "Keep per-call
  regions (Recommended)"): the expansions stay in the evaluator's host stores, each device call moving its region, as
  CH7.3's; resident expansions with mirrored exchanges are CH7.8, off the list.
- [x] **CH7.1a The device RCR kernels.** Record `docs/helmholtz/tasks/CH7.1a.md`. `tetraleaf_kernels::helmholtz_rcr` (M2M,
  L2L, Rotation's M2L; real k, complex k, Yukawa; raised levels; capacities to 119, shared memory bounding the degree) and
  `tetraleaf_tables::helmholtz::device`: every value within 0.67 of the contract C (p + 1) u A (C = 10) on the CPU runtime
  and CUDA, q to 84 and at f64's range, the identities bit for bit; compile 0.09–1.44 s per variant (CUDA).
- [x] **CH7.1b M2M, L2L and Rotation's M2L on the device.** Record `docs/helmholtz/tasks/CH7.1b.md`. `HelmholtzDevice` runs
  M2M (each pass), L2L and the Rotation levels' M2L on `helmholtz_rcr` by default, the host stores' regions per call; the
  device FMM within 1.1·10⁻³ of the host's error (CH7.3d's P2M case; the translations ≤ 2.3·10⁻⁴), P ranks bit for bit, on
  the CPU runtime and CUDA (M6, Grace, H100, dps31); RCR compile 0.05–0.32 s per capacity variant.
- [x] **CH7.1c The stacked GEMM of the matrix M2L levels on the device.** Record `docs/helmholtz/tasks/CH7.1c.md`. Batched's
  and Dense's levels (not Classes') run M2L on Laplace's grouped GEMM unchanged, the split planes as columns of n values,
  per offset A_i, A_r, −A_i (two planes; one: A_r, A_i; Yukawa: A) as groups, n ≤ 441 else the host: locals within
  4.5·10⁻¹⁵ of the host's, the FMM by CH7.1b's reading (≤ 4.6·10⁻⁸ of the host's error), P ranks bit for bit, CPU runtime
  (M6, Grace, x86) and CUDA (H100, A4000); the GEMM 0.05–0.10 s per order. Proposal §6.5 amended (#371's question 1, the user, 2026-12-15: "Q1 as recommended").
- [x] **CH7.2 Device P2P for Helmholtz and Yukawa.** Done with CH7.2a–c (2026-12-14). *Done when:* an accuracy contract as the
  host's; cost per pair against the host and Laplace's device P2P. Also (review 2026-11-19,
  A7; corrected at the H4 gate for c_leaf 4, review 2026-11-24, M17): in f32 the phase bound at
  the default c_leaf = 4 with V pairs as near pairs (Re(k) r ≤ 176, about 1.3·10⁻⁴ per term,
  above D3's ε ≥ 10⁻⁴): the f32 contract decided with c_leaf or the V pairs as near pairs.
  Also (CH7.5f, the user, 2026-12-12: "add both roadmap notes"): the Helmholtz device kernels of H7 (CH7.2, CH7.3,
  CH7.4, CH7.5d) get GPU layouts only, no layout of the CubeCL CPU runtime's own (Laplace's `Cpu` layouts are what
  CHA.19 removes); until CHA.19 they are tested on the CPU runtime through their GPU layouts, and on CUDA.
  Also (the plan to H9.G, 2026-12-12, decisions 7 and 11): this task's PR carries the Helmholtz device operator's
  skeleton, as Phase 4 T5 was for Laplace: every level call and leaf body on the host path unless its kernel exists
  (the fallback per level and kind), P2P the first on the device, the device FMM against the host's end to end on the
  CPU runtime (CI) and CUDA; the kernels' compile time on the first device run stated (Laplace's GEMMs compile per
  degree, and Helmholtz has a degree per level: an inference from proposal §6.5, not measured); f64 only, the f32
  contract above CH7.7's; the cost per pair in CH7.6. *Needs:* CH3.4.
  *Machines:* locust. Split on 2026-12-13 into CH7.2a–c (its plan, `docs/helmholtz/tasks/CH7.2a.md`: the skeleton,
  the kernels and their wiring are three crates' worth of change, more than one reviewable PR); CH7.2 is done when
  all three are.
- [x] **CH7.2a The Helmholtz device operator's skeleton.** Record `docs/helmholtz/tasks/CH7.2a.md`. `HelmholtzFmmBuilder::backend`
  (f64 on the CPU runtime and CUDA; f32, Metal, `pair_calls` and a device on some ranks refused), `helmholtz::device`
  with every kind on the host: the host FMM's bits at 1, 2 and 4 ranks on the CPU runtime (M6, Grace) and CUDA (locust).
- [x] **CH7.2b The device P2P kernels for Helmholtz and Yukawa.** `tetraleaf-kernels`: the pair formulation of
  simd-p2p.md §4.12 on the device (real and complex charges, real k, complex k and Yukawa's one plane, gradients,
  several vectors), and the dipole kernels (charges then moments per source leaf, as Laplace's T8d; CH7.2a's question 1,
  the user, 2026-12-13: "Device dipole kernels too"), GPU layouts only (CH7.5f's note), f64 only (f32 refused, its
  contract CH7.7's); the sine, cosine and exponential CubeCL's built-ins, adopted if the pair terms meet the contract
  below on both backends, else `tetraleaf-simd`'s polynomials as `#[cube]` functions (CH7.2a's question 2, the user,
  2026-12-13: "CubeCL built-ins + rule (Recommended)"). *Done when:*
  the pair terms within the host's contract ((32 + 12 |k| r) u_T and (66 + 12 |k| r) u_T per part) of
  `tetraleaf_ref::helmholtz::p2p` over Re(k) r ≤ 2¹⁰ and Im(k) r ≤ 512, the sums within 10⁻¹⁴ of `direct_sum` (or
  twice the reference's error), the dipole terms within a contract stated in the plan against
  `tetraleaf_ref::helmholtz::p2p::p2p_dipoles`, the order and vector identities bit for bit, on the CPU runtime and
  CUDA.
  *Needs:* CH3.4. *Machines:* locust. Split on 2026-12-13 into CH7.2b1 (the charges) and CH7.2b2 (the dipoles) by the
  size rule (about 1,600 lines with the dipole kernels; `docs/helmholtz/tasks/CH7.2b1.md`); CH7.2b is done when both are.
- [x] **CH7.2b1 The device P2P kernels for charges.** Record `docs/helmholtz/tasks/CH7.2b1.md`. `tetraleaf_kernels::helmholtz_p2p`
  (complex path and Yukawa's, `Cube`/`Plane`, f64): pair terms at most 0.27 of the host's contract on the CPU runtime and CUDA,
  sums within 4.9·10⁻¹⁵; CubeCL's `sin`, `cos`, `exp` adopted by the rule ("CubeCL built-ins + rule (Recommended)").
- [x] **CH7.2b2 The device P2P kernels for dipoles.** Record `docs/helmholtz/tasks/CH7.2b2.md`. `helmholtz_p2p` with
  `source_kind` (a dipole kernel of its own, charges then moments per entry): pair terms at most 0.25 of the plan's
  contract ((32 + 12 |k̂| r) / (176 + 12 |k̂| r) u_T) on the CPU runtime and CUDA, sums within 5.3·10⁻¹⁵ (the terms' bounds).
- [x] **CH7.2c Helmholtz P2P on the device.** Record `docs/helmholtz/tasks/CH7.2c.md`. P2P on the device by default
  (`HelmholtzFmmBuilder::host_fallback` the host's), charges and dipoles: against the host FMM within 5.7·10⁻¹⁶ relative
  L2, errors against the direct sum within 2·10⁻¹⁰ of the host's, P ranks the one-rank device FMM's bits, on the CPU
  runtime (M6, Grace) and CUDA; first-run P2P compile at most 0.084 s (CPU runtime) and 0.144 s (CUDA) per FMM.
- [x] **CH7.3 Device leaf operators.** Done with CH7.3a–d (2026-12-14). P2M, L2P, M2P, P2L with radial recursions. *Done
  when:* against the host operators within error; f64, on CH7.2's skeleton (the plan to H9.G, 2026-12-12). Also (CH7.2a's plan, 2026-12-13): the skeleton keeps the multipoles and locals in the evaluator's host stores; P2M and P2L on the device are the first kinds that write them there, so this task mirrors the exchanges of several ranks (Laplace's Phase 5 T8) or refuses a device on several ranks, decided at its plan. Also (CH8.6a, 2026-12-13): under `PlanRules::global_locals` the evaluator copies the assigned `Global` locals between ranks in the host stores, with the events `SendGlobalLocals` and `ReceivedGlobalLocals` (`tests/shadow/` mirrors them); a device that keeps the locals mirrors them too: CH8.6b made the rule the Helmholtz default (2026-12-14). *Needs:* CH3.1, CH7.2. *Machines:* locust.
  Split on 2026-12-14 into CH7.3a–d (its plan, `docs/helmholtz/tasks/CH7.3a.md`: four operators, three paths, charges and
  dipoles, then the wiring; more than one reviewable PR); CH7.3 is done when all four are. Decided at the plan: the
  expansions stay in the evaluator's host stores, each device call uploads the region it reads or adds into and downloads
  what it added, so every exchange of several ranks runs on the host stores unchanged (no mirror, no refusal).
- [x] **CH7.3a The device P2M and L2P kernels.** Record `docs/helmholtz/tasks/CH7.3a.md`. `tetraleaf_kernels::helmholtz_leaf`
  (the three paths, gradients, vectors, the stride, degrees to 510 within comptime capacities, `LeafLayout::Cube`, f64): at most
  0.28 of the host batched kernels' contracts (C = 10) against `tetraleaf_ref::helmholtz::leaf` on the CPU runtime and CUDA.
- [x] **CH7.3b The device P2L and M2P kernels.** Record `docs/helmholtz/tasks/CH7.3b.md`. `helmholtz_p2l`, `helmholtz_m2p`
  (exact X and W frames, ĥₙ and k̂ₙ upward, the three paths, gradients, vectors, the stride): at most 0.15 of the plan's
  contract (C = 10) against `tetraleaf_ref::helmholtz::leaf::{p2l, m2p}` on the CPU runtime and CUDA.
- [x] **CH7.3c The device dipole terms of P2M and P2L.** Record `docs/helmholtz/tasks/CH7.3c.md`. `source_kind` on
  `HelmholtzP2mInputs` and `HelmholtzP2lInputs` (each entry's charges, then its moments; `default_layout_for`): at most
  0.62 of the plan's contract (C = 10) against `p2m_dipoles`, `p2l_dipoles` and their Yukawa forms on the CPU runtime and CUDA.
- [x] **CH7.3d The leaf operators on the device.** Record `docs/helmholtz/tasks/CH7.3d.md`. P2M, L2P, M2P and P2L on the
  device by default (`host_fallback` the host's), the host stores' regions per call, `host_data`'s ten events listed (C18):
  within 1.1·10⁻³ of the host's error (kD = 100 defaults, P2M, as the host's own two P2M paths differ; elsewhere ≤ 8.6·10⁻⁶),
  errors within 8.4·10⁻⁶ of the host's, P ranks bit for bit, CPU runtime (M6, Grace) and CUDA; compile ≤ 0.54 s per variant.
- [x] **CH7.4 Diagonal M2L and the transforms on the device.** Done with CH7.4a–b (2026-12-15). cubek-fft where D10 adopted it,
  else the transform as a GEMM. *Done when:* as CH4.2 on the device; device locals against
  the host's within error. D10 (signed off 2026-12-12): the transform as a GEMM. Also (CH7.2c, 2026-12-14): the
  kernels' compile time on the first device run stated per backend and degree, as CH7.1's. Also (CH0.5, report §3, §6):
  in f64 cubek-matmul refuses CMMA and its unit strategies run 1.7–13× a plain shared-memory tiled kernel on the
  H100, so the transform's GEMM wants a hand-written kernel; the spike's (`spikes/fft-device`, `gemm_tiled_kernel`)
  ran 11 TFLOP/s at p = 249. *Needs:* CH4.2b, CH7.1b, D10 (not CH0.5: the plan to H9.G, decision 6). *Machines:* locust.
  Split on 2026-12-15 into CH7.4a–b (its plan, `docs/helmholtz/tasks/CH7.4a.md`: the kernels and their wiring are two
  crates' worth of change each, as CH7.1a–b and CH7.3a–d); CH7.4 is done when both are.
- [x] **CH7.4a The device kernels of the diagonal form.** Record `docs/helmholtz/tasks/CH7.4a.md`.
  `tetraleaf_kernels::helmholtz_diagonal` (S → F, the pairs, F → R on `Conversions`' and `DiagonalM2l`'s own values, one
  batched GEMM, no variant per degree): conversions within 6.3 u of 256 against the host and ref (p to 245), the pair
  within 1.47 of 4 (n + 1) u A, the chain within 0.1 E of the host's and 2E of RCR (the host's own worst; read after the
  data, #367's question 1, the user, 2026-12-15: "Accept (Recommended)"), host `mul_add` replicas bit for bit, CPU runtime and CUDA; 27 variants compile in 0.65 s.
- [x] **CH7.4b The diagonal form on the device.** Record `docs/helmholtz/tasks/CH7.4b.md`. The diagonal levels' M2L
  on CH7.4a's kernels by default, signatures per rank with a device (the user at CH7.4a: "Per rank on device
  (Recommended)"): CH7.1b's reading on every planned case (kD = 100, 200, 100 + 2i at ≤ 0.14 % of the host's error), one
  low-frequency case by the form's acceptance (#370's question 1, the user, 2026-12-15: "Accept (Recommended)"); P ranks bit for bit; 7 variants per backend, 14–59 ms each.
- CH7.5 Plane-wave M2L on the device: Laplace's first. Added on 2026-11-05 at the user's
  request, splitting CH7.5: the device kernels of merge and shift (the complex products over
  a box's waves, the merge lists per parent, the shifts to the children), built first on
  Laplace, whose host strategy exists (Phase 6 T13, `M2lStrategy::PlaneWave`) and which on
  a device ran as `Dense` until CH7.5c ("PlaneWave, run as dense on the device",
  `tetraleaf-exec/src/device.rs`); CH7.5d reuses them. The task T13's brief left for afterwards
  (docs/phase6/T13-plane-wave-m2l.md, "Afterwards"): T10 modelled it at 2.4–20× T7's dense
  M2L stage on the H100, larger at high p (`spikes/plane-wave/SPIKE_REPORT.md` §3), with the
  irregular merge lists the open device question. Split on 2026-11-05 (the user, "a/b/c,
  Helmholtz → d"; constraint 1 agreed: new kernels, the device's `PlaneWave` opt-in until
  CH7.5c's sign-off) into:
- [x] **CH7.5a The plane-wave kernels.** Record: `docs/helmholtz/tasks/CH7.5a.md`; tests
  `tetraleaf-kernels/tests/kernels/translate/plane_wave.rs`. `tetraleaf-kernels` only (with read-only
  accessors of `tetraleaf_tables::PlaneWaveTables`), module `plane_wave`: the
  steps of `tetraleaf_tables::plane_wave` (CONVENTIONS §3.14) as kernels, one launch per step
  and level call (the outgoing waves per box and frame, the merge per parent and
  accumulator over a merge list built on the host, the gather with the child shifts, the
  local with the rotation back), the tables uploaded once from plain arrays, explicit `fma`
  chains, no atomics. *Done when:* each kernel bit for bit a host `mul_add` replica of its
  order and within a stated bound of the table function it restates, f32 and f64 on the
  CubeCL CPU runtime (CI), f32 on Metal (the M6, by hand), both on CUDA (locust, by hand),
  every layout; a level call over a full and an adaptive level against
  `PlaneWaveTables::m2l` per pair to rounding and against `tetraleaf_ref::direct::m2l` on
  levels 2, 9 and 16 within T13's quadrature bound (p ≤ 20 f64 in an ignored sweep); two
  launches bit for bit. No `tetraleaf-exec` change. *Needs:* Phase 6 T13 (merged).
  *Machines:* locust, the M6 (Metal).
- [x] **CH7.5b The device's `PlaneWave`.** Record: `docs/helmholtz/tasks/CH7.5b.md`;
  `fmm::DevicePlaneWave`, `FmmBuilder::{device_plane_wave, device_plane_wave_budget}`,
  `device::PlaneWaveReport`, `PlaneWaveScratch::covering`; tests
  `device_common::check_plane_waves`, `tests/mpi_exec.rs` (`check_plane_wave`), the gate in
  `tests/device_fmm.rs`. "The CubeCL CPU runtime in CI" met by hand for `tetraleaf-exec` (no
  CI job builds it with `cpu`; the kernels' tests run in CI): signed off 2026-11-05 as
  recommended. `tetraleaf-exec`'s device path runs M2L under
  `PlaneWave` on CH7.5a's kernels when a builder setting names it (otherwise "PlaneWave,
  run as dense on the device", as before): the merge lists from the V views at build, the
  waves buffer bounded by chunks of parents within the device's scratch budget, the
  launches in the formula of `tests/device_common`; the lists built in the order of CH7.5a's
  test (`Lists::new` in `tetraleaf-kernels/tests/kernels/translate/plane_wave.rs`, the order of
  `src/operator_plane_wave.rs`), several vectors as columns, each chunk's buffers within
  the kernels' 32-bit index range (CH7.5a). *Done when:* `PlaneWave` on the device
  (CUDA f32 and f64, Metal f32, the CubeCL CPU runtime in CI) within 1.1× `Dense`'s errors
  against the direct sum at the C3.2 cube and the C3.3 Plummer sphere (T13's requirement 1,
  f64 p = 8, 12, 18 and f32 p = 8), device locals against the host `PlaneWave`'s within the
  stated bound, bit for bit from run to run and on P ranks against the one-rank device run;
  constraint 1: without the setting every strategy, the device's `PlaneWave` and Laplace's
  defaults bit for bit, the device `Auto` unchanged. *Needs:* CH7.5a. *Machines:* locust,
  the M6 (Metal).
- [x] **CH7.5c Measured, and adopted or dropped.** Record: `docs/helmholtz/tasks/CH7.5c.md`;
  report `tetraleaf-validate/results/helmholtz-ch7-5c.md`; `fmm::DevicePlaneWaveLayout`,
  `FmmBuilder::device_plane_wave_layout`, `device::{default_plane_wave_budget,
  CUDA_PLANE_WAVE_WIDE_UNITS, CUDA_PLANE_WAVE_WIDE_FROM, METAL_PLANE_WAVE_BUDGET}`,
  `layout_sweep --part planewave`. Adopted (signed off 2026-11-06: "sign off all three
  questions as recommended"): `DevicePlaneWave::Kernels` the default of `PlaneWave` on every
  device (`Dense` the named opt-out), cubes of 128 units on Metal and on CUDA to p = 12 and
  of 256 on CUDA from p = 13, Metal's plane-wave budget 1 GB, the kernels kept; the device
  `Auto` unchanged (CH7.5e); D9 by the device executables and gates on the CPU runtime,
  Metal and CUDA and one ABBA run of `tetraleaf-bench --backend cuda` against `main`.
  The device M2L stage and the evaluation
  under CH7.5b's setting against T7's dense M2L at f64 p = 8, 12, 18 on locust's H100 (f32
  p = 8 on the M6's Metal), with the kernels' layouts measured (CH7.5a's `GPU_UNITS` = 128
  is a first choice; the merge's irregular lists are the spike's open question) and the
  chunk budget (CH7.5b: `device_plane_wave_budget`, default the translation scratch
  budget; CH7.5b's gate printed, unmeasured, the cube at f64 p = 8 on the H100 slower than
  `Dense` and the Plummer sphere faster); Laplace's
  device gates and benchmarks within noise (D9). *Done when:* the report gives both; adopted as the device's `PlaneWave` where it wins at
  p ≥ 12 (T13's gate; the setting becomes the default of `PlaneWave` on the device), else
  `PlaneWave` stays `Dense` on the device and the kernels are dropped; the device `Auto`
  unchanged (a change to it is a sign-off). *Needs:* CH7.5b. *Machines:* locust, the M6.
  *Sign-off:* adoption on the device.
- [x] **CH7.5d Exponential M2L on the device**, if D8 adopted it on the host. Done as CH7.5d1 (the kernels) and CH7.5d2 (the
  device operator). On CH7.5a's
  merge and shift kernels, with the Helmholtz conversions (CH6.1c's pair chain) and the
  quadrature per level (CH6.1e). *Done when:* as CH6.1 on the device. *Needs:* CH7.5c,
  CH6.2, CH7.1b, D8. *Machines:* locust. Leaves H7.G's
  *Needs* after CH7.5e if not merged by the night of 2026-12-16 (the plan to H9.G, decision 8). CHA.6 (one plane-wave
  traversal) is recommended before it and is not a *Need*.
  Split on 2026-12-15 at its plan (two crates' worth of change each, as CH7.4a–b and CH7.1a–b); CH7.5d is done when
  both are:
- [x] **CH7.5d1 The device kernels of the Helmholtz exponential M2L.** Record `docs/helmholtz/tasks/CH7.5d1.md`.
  `tetraleaf_kernels::helmholtz_plane_wave` (outgoing, merge, gather, local on one level's tables, CH7.5a's lists; real,
  complex k, Yukawa; p to 47 by capacity, 35 on a 32 kB cube): each step within 0.29 of 4 L u A of the host's and bit for
  bit its `mul_add` replica (`fma_may_split`); level calls within 1.5e-14 of the host's merge and shift, device/host
  against RCR ≤ 1.000016 (coefficients and potentials); CPU runtime, H100, RTX A4000; 44 variants in 2.0 s.
- [x] **CH7.5d2 The exponential M2L on the device.** Record `docs/helmholtz/tasks/CH7.5d2.md`. The waves' levels' M2L on
  CH7.5d1's kernels by default, by chunks of whole parents within the host's waves bound: errors ≤ 1.0015× the device's
  Rotation's (ε = 10⁻³ to 10⁻⁸, real and complex k, Yukawa), locals within 4.9e-15 of the host's, P ranks and the
  budget's floor bit for bit; CPU runtime, H100 and RTX A4000.
- [x] **CH7.5f CubeCL 0.11.4 and cubek 0.3.1.** Record: `docs/helmholtz/tasks/CH7.5f.md`; report
  `tetraleaf-validate/results/helmholtz-ch7-5f.md`. Pins `=0.11.4` (the user: "=0.11.4 (Recommended)", over the
  0.11.3 first named) and `=0.3.1`; GPU outputs bit for bit 0.11.0's. The CPU runtime on AArch64 splits explicit fmas
  (cubecl #1833): its identities bounded ("Move; relax CPU-runtime bits"), CONVENTIONS §3.13 amended ("apply the wording
  in this PR"); `ExpandCpuKernel`'s 100× compile fixed on the CPU runtime ("go with option 2"). D9: no kernel slower
  (M2L within 1.2 %), one evaluation row 0.11.4 faster, adopted ("Adopt 0.11.4 (Recommended)"). Follow-ups CH7.2's note, CHA.19.
- [x] **CH7.5e The device `Auto` on `PlaneWave`.** Record `docs/helmholtz/tasks/CH7.5e.md`; report
  `tetraleaf-validate/results/helmholtz-ch7-5e.md`. On CUDA `Auto` takes `PlaneWave` on merge and shift at f64 p = 6–20 and
  f32 p = 6–10 (`tune::CUDA_PLANE_WAVE_F64`, `CUDA_PLANE_WAVE_F32`), `Dense` elsewhere, no N term (with `Auto`'s near pairs the
  evaluation 0.37–0.93× at N ≥ 10⁶, ≤ 1.00× below; errors ≤ 1.07× `Dense`'s); the strategy decision static there; Metal and the
  CPU runtime unchanged. Signed off 2026-12-16 (#381; the user: "Adopt (Recommended)"; proposal §10 "Amend inline (Recommended)"). Follow-up CH7.5g.
- [ ] **CH7.5g The near rule's cost model on the device.** Added on 2026-12-16 at CH7.5e's plan (the user: "Off-list
  follow-up (Recommended)"; off the priority list): under `Auto` a device build converts the W and X pairs by the host rule's
  cost model (Kathleen's constants), whatever the device resolves to, and a named strategy by its own host model. Measure the
  device's near-pair crossovers (P2P against M2P/P2L per backend, precision and p, as Phase 6 T12 did on the host) and propose
  device constants. *Done when:* the report gives the device crossovers on CUDA and whether they move `Auto`'s near pairs by
  more than the noise of the evaluation; a change of default on sign-off; D9. *Needs:* CH7.5e. *Machines:* locust.
- [x] **CH7.6 Device performance against FMM3D at matched accuracy.** Record `docs/helmholtz/tasks/CH7.6.md`; report
  `tetraleaf-validate/results/helmholtz-ch7-6.md` (2026-12-16, locust, 18 rows, 838 launches, the top cap 1 GiB per node).
  The host ÷ FMM3D 0.33 / 0.34 at its best split (4 × 18), 4 flagged at kD = 10; the device (1 × 72, labelled apart) ÷
  FMM3D 1.87 / 1.95 (0.45 on the large rows), its evaluation 1.18× the host's 1 × 72 (faster on 14 of 51), M2L 0.82×, the
  per-call regions' transfers its cost (CH7.8). As CH4.5, the device
  path beside the host's. From 2026-12-12 (the plan to H9.G, decisions 9 and 11) the locust runs of CH9.1's matrix on
  CH9.1a's harness, H7's one timing campaign: the device path beside the host's and FMM3D on locust's node, with the
  device kernels' times and the cost per pair that CH7.1–CH7.4 leave to it; its tables are this gate's component and
  CH9.1c cites them. Also (CH9.1a1): relink locust's FMM3D driver first (`tools/fmm3d/build.sh driver`; it predates
  CH9.0b2's dipoles), the matches from Kathleen's grid (`GRID_DIR`), and the campaign announced to the other lanes (the
  quiet gate cannot see another lane's `helmholtz_*` launches: one user). From CH9.1a1's question 3 (the two-hour budget):
  the 16 host and FMM3D rows of `helmholtz-ch9-1a.md` §6, `EPS=T3 SPLITS=2x36 REPEAT=1`, about 1.64 h, the device rows
  beside them. Also (CH9.1b; the user, 2026-12-15: "4 splits (Recommended)"): ours at four splits, `SPLITS="72x1 4x18
  2x36 1x72"` (`CROSS_SPLIT=2x36`), read at each case's best as on Kathleen (2 × 20 was 1.19× the best there under
  `Assigned`), about 2.2 h. Also (CH8.9): the top's byte cap is 1 GiB per node from CH8.9 (4 GiB from CH8.2); the record
  names the cap its runs ran under. *Needs:* CH7.2, CH7.3, CH7.4, CH4.5, CH9.1a.
  *Machines:* locust.
- [ ] **CH7.7 Helmholtz on the device in f32 and on Metal.** Added on 2026-12-12 by the plan to H9.G (decision 7), off
  the priority list and not in H7.G's *Needs*. *Done when:* the f32 items of CH7.1 (review 2026-11-12, M9: the degrees
  f32 supports; the f32 RCR tables of CH2.3b's probe; M30; M34) and of CH7.2 (A7, M17: the phase bound at c_leaf = 4)
  settled as accuracy contracts or refusals; f32 on CUDA and on Metal within them, or refused; D3 read again. *Needs:*
  CH7.1, CH7.2, CH7.3. *Machines:* locust, the M6 (Metal).
- [ ] **CH7.8 The Helmholtz expansions resident on the device.** Added on 2026-12-15 at CH7.1a's plan (the user: "Keep
  per-call regions (Recommended)"), off the priority list and not in H7.G's *Needs*. With CH7.1b and CH7.3d the device
  calls move the host stores' regions (a level's multipoles, a window's locals) per call. *Done when:* the multipoles and
  locals resident on the device, every `HostData` event moving exactly what its exchange sends and receives (Laplace's
  Phase 5 T8; the assigned `Global` locals of CH8.6b), the host-fallback kinds through a mirror, P ranks bit for bit;
  the transfers per evaluation against CH7.6's. Also (CH7.4b): with a device the host operator still sizes its per-rank
  signature store at build, which a device-run diagonal level never fills (per node before CH7.4b): skip it where the
  device takes the level. *Needs:* CH7.1b, CH7.6 (its transfers' share). *Machines:* locust.
- [ ] **H7.G Gate.** `/milestone-gate H7`. *Needs:* every task above but CH7.5g, CH7.7 and CH7.8; CH7.5e, then CH7.5d, leave this line if
  not merged by the night of 2026-12-16 (the plan to H9.G, decision 8) and stay open off the list.

## H8: Distributed path

**Gate:** Kathleen scaling at kD of a few hundred, rank-invariant.
Condensed at the gate (2026-12-14); the lines in full in `git show 28debd14:docs/helmholtz/roadmap.md`.

- [x] **CH8.0 One copy of the M2L tables per node.** Done as CH8.0a–d (split 2026-12-09, the user: "a–d as proposed
  (Recommended)"); every table family one copy per node in MPI shared windows, bit for bit.
- [x] **CH8.0a The node window.** #319; record `docs/helmholtz/tasks/CH8.0a.md`, design `docs/design/node-tables.md`:
  `tetraleaf-node` (`NodeWindow`, `unsafe` in `src/window.rs` alone), the finalisation guard. *Sign-off:* the `unsafe`
  exception, 2026-12-09 on #319.
- [x] **CH8.0b The M2L families' tables per node.** #320, `tetraleaf-validate/results/helmholtz-ch8-0b.md`: Dense, Batched,
  Classes per node behind `NodeTables::PerNode`.
- [x] **CH8.0c1 The diagonal form's tables per node.** #321, `helmholtz-ch8-0c1.md`: 130/499 MB per node against 5.2/20.0 GB.
- [x] **CH8.0c2a The coarse levels' signatures per node.** #322, `helmholtz-ch8-0c2a.md`: kD = 1000 levels 2–3 back on the
  form at 40 × 1, 12.9 against 53.4 s.
- [x] **CH8.0c2b The diagonal tables filled in parallel on the node.** #323, `helmholtz-ch8-0c2b.md`: 17–19× at 40 × 1.
- [x] **CH8.0c3 The RCR tables per node.** #324, `helmholtz-ch8-0c3.md`: 57/363 MB per node against 2.3/14.5 GB.
- [x] **CH8.0d The window's measurements and default.** #326, `helmholtz-ch8-0d.md`: `NodeTables::Auto` the default (per
  node above one rank per node), 0.35–0.52× the memory at 40 × 1. *Sign-off:* "Q1-3 as recommended", 2026-12-10.
- [x] **CH8.1 Byte cap for the replicated top; exchange of the high-frequency levels.** Done with CH8.1a, CH8.1b and
  CH8.1d (CH8.1c closed unrun into CH8.2); ticked at the gate (review 2026-12-14, G4).
- [x] **CH8.1a The replicated top and the held stores measured.** #333, `helmholtz-ch8-1a.md`: R 20–43 % of a node's peak
  Pss; multipoles exchanged. *Sign-off:* "Q1-3 as recommended", 2026-12-12 (proposal §6.6).
- [x] **CH8.1b The byte cap.** #336, `helmholtz-ch8-1b.md`: `TopCap`, `TopExchange::with_cap` (Laplace keeps the box cap),
  `TopBytes::PerNode` the Helmholtz default. *Sign-off:* the plan's questions 1–4 and the PR's question 1, 2026-12-12.
- [x] **CH8.1c The cut's weights with the top tree.** Closed unrun on 2026-12-12 into CH8.2.
- [x] **CH8.1d The local store without the ghosts' locals.** #343, `helmholtz-ch8-1d.md`: stores per rank −42 to −47 %, bit
  for bit. *Sign-off:* "Accept as placement (Recommended)", 2026-12-13.
- [x] **CH8.2 Kathleen scaling at kD of a few hundred.** #347, `helmholtz-ch8-2.md`: strong efficiency 1→4 0.56–0.68, the
  cap 4 GiB per node, the cut off, checksums the same over 40–640 ranks. *Sign-off:* "Adopt 4 GiB (Recommended)", "Keep off
  (Recommended)", "Before H8.G", 2026-12-13.
- [x] **CH8.6 The `Global` boxes' work at many ranks.** Done as CH8.6a–b (split 2026-12-13); record
  `docs/helmholtz/tasks/CH8.6.md`.
- [x] **CH8.6a The assigned `Global` locals in `tetraleaf-plan`.** #349, `helmholtz-ch8-6a.md`: `PlanRules::global_locals`,
  `LocalExchange` (Laplace off). *Sign-off:* "Accept as placement (Recommended)", "Panic is fine (Recommended)", 2026-12-14.
- [x] **CH8.6b The Helmholtz FMM on the assigned locals.** #352, `helmholtz-ch8-6.md`: `GlobalAssignment::Assigned` the
  default, 4 × 40 −9.4 to −19.8 %, efficiency 1→4 0.63–0.74, bit for bit. *Sign-off:* "Keep constants (Recommended)",
  2026-12-14.
- [ ] **CH8.6c The assigned `Global` locals in the overlapped far field.** Added at CH8.6's plan (question 4, the user,
  2026-12-13: "ok. as recommended by you"), off the priority list and not in H8.G's *Needs*. CH8.6a refuses
  `evaluate_overlapped` under the rule (no caller: the Helmholtz FMM has no overlapped path, Laplace never sets it).
  *Done when:* `far_field` posts each level's copies after its calls and waits before the next level's L2L, the events in
  order, the overlapped recorder and the shadow check passing, bit for bit with the blocking path. *Needs:* CH8.6a.
- [x] **CH8.3 The translations above level 2.** `helmholtz-ch8-3.md`, record `docs/helmholtz/tasks/CH8.3.md`: no M2M
  into or L2L out of a level above the first far level (the coarsest a V, W or X pair reads, agreed) or a pruned one, and
  no table between them; W1 at kD = 1000 (Kathleen 1 × 40) level 1's 151.2 MB a node and 0.82 + 0.09 s of calls gone,
  bit for bit.
- [ ] **CH8.4 The table store under the tables per node.** Added at CH8.0d (its record, "The sign-off and the default"),
  off the priority list and not in H8.G's *Needs*. Under the default (`NodeTables::Auto`, per node above one rank per node)
  each rank's store holds only its share of the diagonal and RCR parts (`assign_units`, by the node's size and the choice),
  so a sweep over k (CH2.2c's octave) takes from the stores only the parts whose owner stays the same: `helmholtz_m2l`'s
  `check_diagonal_store` at k doubled rebuilt level 4's 16 parts on rank 1 of 2 (M6). *Done when:* the reuse of a sweep
  under per node measured (parts built and taken, the build's seconds) on W1 over kD = 250, 500, 1000 at 40 × 1 against per
  rank, and either an assignment that keeps a part's owner across k or the reason it is not worth one. *Needs:* none.
- [x] **CH8.5 The waves buffer for the levels with V pairs.** `helmholtz-ch8-5.md`, record `docs/helmholtz/tasks/CH8.5.md`:
  a level with waves and no V pair on any rank takes no waves tables, buffer or scratch, keeping its M2L, degrees and cost;
  W1 at 10⁻⁸ (Kathleen 1 × 40) −0.6 GB a node of tables, the 8.6 GB buffer never resident (Pss −0.586 GB), bit for bit.
- [x] **CH8.7 The cut and the assigned locals beyond uniform workloads.** `helmholtz-ch8-7.md`, record
  `docs/helmholtz/tasks/CH8.7.md`: under `Assigned` the cut stays off (+8.0 % W1, +0.4 % W2, −6.7 % Plummer on AVX-512 only
  at 4 × 40), the 4 GiB cap stays (±0.3 %), 40 × 1 beats 4 × 10 at 4 nodes by 4.8–8.2 %, 10⁻⁸ and complex k bit for bit
  over 160 and 40 ranks; the rule on the plan in hand (`Plan::with_global_locals_on`). *Sign-off:* "Add it (Recommended)",
  "As proposed (Recommended)" ×2 at the plan, "Keep off (Recommended)", 2026-12-15.
- [x] **CH8.8 The multipole exchange's buffers per node.** `helmholtz-ch8-8.md`, record `docs/helmholtz/tasks/CH8.8.md`:
  `MultipoleBuffers::Shared` (one level's buffers at a time) the Helmholtz default, held 0.33–0.37× per node, the node's
  peak −1.4 to −2.2 GB on W1 kD = 1000, time −0.1 %, bit for bit; Laplace keeps `PerLevel`. *Sign-off:* "A: one level at a
  time (Recommended)", "As proposed (Recommended)", "Panic is fine (Recommended)" at the plan; "Adopt Shared
  (Recommended)", "Follow-up task (Recommended)", "Accept as placement (Recommended)", 2026-12-15.
- [x] **CH8.9 The top's byte cap under the shared exchange buffers.** `helmholtz-ch8-9.md`, record
  `docs/helmholtz/tasks/CH8.9.md`: under `Shared` 1 GiB per node gives the lower peak in all eight cases (W1 kD = 1000,
  W3 kD = 500 at 1, 2, 4 × 40, W1 and W3 kD = 500 at 4 × 160; −1.2 to −2.8 GB), −1.1 % time on both at 4 × 40, bit for bit:
  `TOP_NODE_BYTES` 1 GiB again, §6.6 amended. *Sign-off:* the reading, "As proposed (Recommended)", 2026-12-15.
- [x] **H8.G Gate.** Report `docs/helmholtz/gates/H8.md` (with HR's and H0's); review `docs/reviews/2026-12-14-H8.md`.
  Closed 2026-12-14 (the user, 2026-12-14: "Close all three (Recommended)", "Apply C1–C4 (Recommended)", "Accept all (Recommended)", "Keep CH9.1d off (Recommended)"): corrections C1–C4 (proposal Appendix A); the gate's runs on Kathleen (692266: the H2
  and H5 gates' cases at 4 × 10 under the 4 GiB cap and `Assigned`, 72 of 72 rows identical; 692267, 692286: the 2-node
  correctness job); the triage (CH8.7, CH8.8 off the list; CHA.20 on the Kathleen lane; the Alsos).

## H9: The final comparison with FMM3D

**Gate:** CH9.1, our FMM with every optimisation and default beside FMM3D, in depth.

- [x] **CH9.0 Helmholtz dipole sources.** D5's task (signed off 2026-10-29: "dipoles get a later, separate task"),
  added at the H1 gate (the user, 2026-11-19, on #230: "Add CH9.0"); done in CH9.0a and CH9.0b (CH9.0b1–b2), CH9.0c
  (a SIMD dipole P2P) off the list. Records: `docs/helmholtz/tasks/CH9.0a.md`, `CH9.0b1.md`, `CH9.0b2.md`.
- [x] **CH9.0a The dipole convention and the reference.** Record: `docs/helmholtz/tasks/CH9.0a.md`. CONVENTIONS
  version 5: §3.15 "Dipole sources" (complex moments, d · ∇_y G_k) and CH2.3b's f64 range; `tetraleaf-ref`'s dipole
  P2P, direct sum, P2M and P2L against differences, the direct sum and Laplace's dipoles. Signed off 2026-12-12 on #338: "Q1-2 as recommended".
- [x] **CH9.0b The host FMM's dipoles.** Done in CH9.0b1 (the source type) and CH9.0b2 (W1, W3 and FMM3D's dipoles);
  split on 2026-12-12 (its plan, one PR too large).
- [x] **CH9.0b1 The host FMM's dipole source type.** Record: `docs/helmholtz/tasks/CH9.0b1.md`.
  `HelmholtzFmmBuilder::sources` and `HelmholtzFmm::evaluate_sources` (Laplace's `SourceType`); the dipole terms after
  the charges' in P2M, P2L and P2P by `tetraleaf-ref`'s operators; within the charges' bounds on the MPI tests' trees
  (at most 0.19 ε), the one-rank FMM and threads bit for bit, the charges' outputs `main`'s by checksum. Signed off
  2026-12-12 on #340: "Q1 as recommended" (CH9.0c off the list; CH9.1b's dipole rows on the reference P2P).
- [x] **CH9.0b2 Dipoles on W1 and W3, and FMM3D's.** Report: `tetraleaf-validate/results/helmholtz-ch9-0b2.md`.
  `--sources` and `--moments` in `helmholtz_accuracy` and `helmholtz_fmm3d`, FMM3D's driver for dipoles. Under the
  defaults every one of 498 rows (W1 and W3, real, complex and imaginary k, 10⁻³–10⁻⁸, real, complex and normal moments;
  NEON, AVX-512, AVX2) within ε, at most 0.363 ε; no dipole degree term needed. FMM3D's `dipvec` is §3.15's d (3·10⁻¹⁶)
  and meets its eps but at 10⁻³ on kD 100, as its charges.
- [x] **CH9.0c A SIMD dipole P2P for Helmholtz.** Added at CH9.0b1, off the list (its question 1; the user on #340,
  2026-12-12: "Q1 as recommended"); taken by name on 2026-12-14 (`/next-task CH9.0c`). Done in CH9.0c1 (the kernels) and
  CH9.0c2 (CH9.0c2a, the FMM on them; CH9.0c2b, the dipoles' prices).
- [x] **CH9.0c1 The Helmholtz and Yukawa dipole P2P kernels.** Record `docs/helmholtz/tasks/CH9.0c1.md`; design
  `docs/design/simd-p2p.md` §4.13. `evaluate_helmholtz_dipoles` and `evaluate_yukawa_dipoles`. Errors at most 10.5u and
  35.1u, plus 8.6u and 15.3u per unit |k| r, against the derived (76 + 12 |k| r) u_T and (400 + 48 |k| r) u_T (NEON on
  the M6; AVX2 and AVX-512 on Kathleen, 692347). Laplace's code is `main`'s, so no D9. Signed off at its plan on
  2026-12-14: "Go ahead (Recommended)", "Split c1/c2 (Recommended)".
- [x] **CH9.0c2 The FMM's dipole P2P on the kernels, its prices and times.** Done in CH9.0c2a and CH9.0c2b (split on
  2026-12-14, its plan).
- [x] **CH9.0c2a The FMM's dipole P2P on the kernels.** Report `tetraleaf-validate/results/helmholtz-ch9-0c2a.md`,
  record `docs/helmholtz/tasks/CH9.0c2a.md`. Errors on CH9.0b2's 489 rows within 1.01× the reference P2P's (NEON,
  AVX-512, AVX2). The FMM's P2P 10.2–10.8× faster on Kathleen and 2.7–3.1× on locust; a dipole costs 1.1–1.6× a
  charge (CH9.0c2b's input).
- [x] **CH9.0c2b The dipoles' prices.** Report `tetraleaf-validate/results/helmholtz-ch9-0c2b.md`, record
  `docs/helmholtz/tasks/CH9.0c2b.md`. A dipole costs P2P 1.28–1.59× and P2M 8.2–11.3× a charge in the FMM (P2L
  unmeasured). With these prices no class's evaluations were faster (A/B 1.010×, 0.994×, 1.002×), so the default stays
  `DipolePricing::Charges` and `Measured` is opt-in. Signed off on #365, 2026-12-15: "1-3 as recommended".
- [x] **CH9.0c3 A batched host dipole P2M and P2L.** Report `tetraleaf-validate/results/helmholtz-ch9-0c3.md`, record
  `docs/helmholtz/tasks/CH9.0c3.md`. `LeafDipoles` in `tetraleaf_tables::helmholtz::leaf` (contract C = 10, worst 0.43);
  the dipoles' P2M 0.18–0.24× `main`'s and the evaluations 0.77–0.99×, with the errors equal (Kathleen 692691, locust).
  A dipole's P2M now costs 1.8–2.3× a charge's (it was 8–11×); P2L is still too rare to measure. Off the list (the user
  on #365: "1-3 as recommended").
- [ ] **CH9.1 The final comparison with FMM3D.** Added on 2026-11-07 (the user: "can you
  schedule an in depth comparison with fmm3d when all optimizations are applied?"), after the
  last optimisation: H4 to H8 closed and every default signed off (D7, D8, the device
  `Auto`). Our FMM with its defaults beside `hfmm3d` (the `default` and `fastker` builds,
  and CH6.2d's patched `timed` builds for the breakdown) on one node of locust and
  Kathleen (the M6 dropped on 2026-12-12, the user: "All timed runs should be outside the M6"), as Laplace's T9 (`tetraleaf-validate/results/phase6-fmm3d.md`) and CH4.5, in depth:
  - accuracy: for each of our tolerances (10⁻³ to 10⁻⁸, D1) FMM3D at the same requested ε
    and at the eps of the closest error (matched accuracy); both against the same sampled
    direct sum, with the full-target crosscheck and the worst box;
  - the reference workloads W1–W4 (D12) over D1's range (kD ≤ 500), complex k and Yukawa
    where FMM3D meets its eps (CH2.5, CH5.3), real and complex charges, potentials and
    gradients, several vectors (FMM3D's vectorised interface), dipoles (CH9.0);
  - time: the build (FMM3D's setup) apart from the evaluation, and the evaluations after
    which ours is ahead; per stage and per level (FMM3D's from CH6.2d's patch: the M2L per
    level, lists 3 and 4, P2P), at one thread and on the whole node (FMM3D's OpenMP on every
    core, ours at the node's best ranks × threads split and at 1 × N, review 2026-11-19, B6),
    with FMM3D's OpenMP binding stated (B8), each machine quiet for the whole
    run (no other jobs; locust's load sampled during the runs);
  - memory: the peak resident size per node;
  - the device path (CH7.6) beside the host's, and our multi-node runs (H8) labelled apart:
    FMM3D runs on one node.
  *Done when:* the report has these tables on the two machines; every case where FMM3D is
  more than 1.1× faster at matched accuracy is traced to its stage and level, with its cause
  or a follow-up task; CH4.5's and CH7.6's results cited where unchanged. Also (the H4 gate's
  triage, the user on #258, 2026-11-24: "Accept all (Recommended)"; review 2026-11-24): both FMM3D variants on every case, the density cases
  included (B11); the match also as the fastest eps within 5 % of the closest error, beside the
  closest (B13); W1 with the constant density at kD = 350 and 700, three ε, off the degree
  rule's calibration octaves (M16); Laplace at f64 p = 8 and 12 under its defaults (PlaneWave)
  beside `lfmm3d`, with a sphere's surface and a constant density beside the random charges
  (B14, B15). Also (the H4 gate's second run, the user on #262, 2026-11-25: "Accept all (Recommended)"; review 2026-11-25): W2 with the constant density at kD = 750 and
  1000 with the box measure, where the worst box's growth with kD (29–76 ε from kD = 175 to 500)
  may pass 100 ε (M21); W1 with the constant density at kD = 100.53 and 502.65, near the single
  layer's zeros kD = 2πn (M22); CH4.5's comparison and CH4.4b's mapping by level and class under
  the default, which CH4.8b raised by one degree after the cap (B16; the gate's §0.4). Also (the H2 gate's triage, the user, 2026-12-04: "Accept all (Recommended)"; review 2026-12-03, B19, M26, L8): the constant density's all-target ℓ2 beside the samples; one regular volume grid with the constant density (a field that cancels in the interior), on Yukawa and real k; Helmholtz and Yukawa in tetraleaf-bench, or a recorded no (`helmholtz_accuracy` the Helmholtz benchmark). Also (the H5 gate's triage, the user, 2026-12-07: "Accept all (Recommended)"; review 2026-12-06, A18, A20, B24): the matched accuracy names its density (on random charges under complex k ours at 10⁻³ may match FMM3D at 10⁻⁶); the φ step it ran stated, the rustfft build beside the default; M21's worst box read in §9.1's measure as defined (every target against FMM3D at 10⁻¹²). Also (the H5 gate's second run, its triage, the user, 2026-12-08: "Accept all (Recommended)"; review 2026-12-08, M33, M18): M26's regular volume grid with the constant density also under complex k at Im kD 5–10 (the default's S models the sphere); real k at 30–40 points per wavelength (M18's real-k part, without an owner until now). *Needs:* H4.G, H5.G,
  H6.G, H7.G, H8.G, CH9.0. *Machines:* locust, Kathleen. Split on 2026-12-12 (the plan to H9.G, decisions 3, 9 and 11)
  into CH9.1a–c, with CH7.6 its locust runs: the matrix in tiers within about 12 hours per machine, the rows beyond it
  listed as not run, each with a follow-up.
- [x] **CH9.1a The harness and the matrix.** *Done when:* CH9.1's matrix written out in tiers (the core rows first:
  W1–W4 over D1's range under the defaults, both FMM3D builds, matched accuracy; then the "Also" rows by the gate that
  asked for them), each row with its machine and its time from a dry run, the total within about 12 hours per machine
  and the rows beyond it listed as not run; the harness runs a tier per launch, keeps FMM3D's results and the sampled
  direct sums for reuse (they do not depend on our code), and names the settings and the φ step it ran; a dry run on
  Kathleen and on locust gives the seconds per case. FMM3D's runs, the references and the one-rank rows may start once
  the dry run passes, before H8.G. *Needs:* CH4.5. *Machines:* Kathleen, locust.
  Split on 2026-12-13 into CH9.1a1 and CH9.1a2 (its plan: the harness's features and the dry runs on two machines,
  one PR too large); done in CH9.1a1, CH9.1a2 off the list with the rows it serves (CH9.1d; CH9.1a1's question 3).
- [x] **CH9.1a1 The matrix, the harness and the dry run.** Report `tetraleaf-validate/results/helmholtz-ch9-1a.md`, record
  `docs/helmholtz/tasks/CH9.1a1.md`. 99 rows in six tiers, `ch9-1-runs.sh` (a tier per launch, FMM3D's store, the
  oracle's cache, the settings and φ step named); the dry run passed on Kathleen and locust (tiers 1–5 about 28 h per
  machine). Signed off: the user on #344, 2026-12-13, given in the Kathleen lane and relayed by it: Q1 "Yes", Q2 "Yes", Q3 "the two-hour budget (Kathleen lane's proposal)"; Q4 moot, Q5 superseded by the protocol.
- [ ] **CH9.1a2 The harness's remaining rows.** Off the priority list at CH9.1a1's question 3 (none of its rows is in
  the two-hour budget); CH9.1d's first part. *Done when:* the rows CH9.1a1 marks CH9.1a2 run in the harness:
  several vectors (FMM3D's `hfmm3d_s_c_g_vec` in the driver, ours `--vectors`) and potentials only (`hfmm3d_s_c_p`,
  ours without gradients) in `helmholtz_fmm3d` and the driver; ours per level and the memory per node in `compare`
  (`--levels`, `--node-memory`); a regular volume grid workload (M26, M33; W1–W4 unchanged point for point); the
  constant density in Laplace's T9 problems (B15) and its sweep under Laplace's defaults (PlaneWave, B14; T9's is
  `--strategy batched`); each with its dry-run seconds on Kathleen and locust and the matrix's cut redone. *Needs:*
  CH9.1a1. *Machines:* Kathleen, locust.
- [x] **CH9.1b The Kathleen runs.** Report `tetraleaf-validate/results/helmholtz-ch9-1b.md`, record
  `docs/helmholtz/tasks/CH9.1b.md`. The 20 rows of the two-hour budget on one node (692477, 1 h 26 min, no launch failed),
  ours at four splits (the user, 2026-12-15: "4 splits (Recommended)"): 4 × 10 the node's split under `Assigned` (A27);
  ours ÷ FMM3D gmean 0.48–0.52, 9 cases flagged (kD = 10, W4's sphere), the dipole rows rerun on CH9.0c2a's P2P; 2 and 4
  nodes labelled apart (the user: "As proposed (Recommended)"), efficiency to 4 nodes 0.46–0.74.
- [ ] **CH9.1c The report.** *Done when:* CH9.1's *Done when* on the two machines, from CH9.1b's and CH7.6's tables:
  every case where FMM3D is more than 1.1× faster at matched accuracy traced to its stage and level, with its cause or a
  follow-up task; the rows not run listed, each with a follow-up; the open tasks off the list ranked by the cases they
  would move. *Needs:* CH9.1b, CH7.6, CH9.0b, H7.G, H8.G. Split on 2026-12-14 into CH9.1c1 and CH9.1c2 (the Mac lane,
  to have the tools ready before the campaign lands; the user: "yes, start option 1"; record `docs/helmholtz/tasks/CH9.1c1.md`).
- [x] **CH9.1c1 The report's tools.** Record `docs/helmholtz/tasks/CH9.1c1.md`. *Done when:* `helmholtz_fmm3d compare` prints our seconds per level and kind
  (table "Levels"); `tools/helmholtz/ch9-1c-tables.py` makes the comparison at both matches (ours build + one evaluation
  over FMM3D's faster build's call, the evaluations after which ours is ahead, the memory), flags every case above 1.1×
  under either match (the rule in the record, fixed before the runs), lists the flagged cases for `ch9-1-runs.sh`'s new
  stage `trace` (FMM3D's timed builds and ours, one launch each) and makes the trace by stage and level, the accuracy
  table and the rows not run with their follow-ups, each with a selftest case; an M6 smoke run through every stage and
  table (correctness only). *Needs:* CH9.1a1. *Machines:* none timed.
- [ ] **CH9.1c2 The report from the campaign.** CH9.1c's *Done when* on CH9.1c1's tools: the `trace` stage on each
  machine's flagged cases, each traced case's cause or follow-up task, the rows not run each with its follow-up, the
  off-list tasks ranked by the cases they would move. Also (review 2026-12-14, B34): the memory column names peak or growth, on both sides. Also (CH9.1b): Kathleen's
  out-dir is `fmm-archive/kathleen/runs/ch9-1b/node-current` (the dipole rows on CH9.0c2a's P2P), its trace list the
  report's §3; ours read at each case's best split of four, ties to the split with more ranks. Also (CH8.9): CH9.1b's
  multi-node rows ran under the 4 GiB cap, the default from CH8.2 to CH8.9 (1 GiB since; −1.1 % at 4 × 40 in CH8.9 §2):
  the report names it beside them. *Needs:* CH9.1c1, CH9.1b, CH7.6, CH9.0b, H7.G, H8.G.
  *Machines:* Kathleen, locust (the trace only).
- [ ] **CH9.1d The matrix beyond the two-hour budget.** Added at CH9.1a1 (the user on #344, 2026-12-13, given in the Kathleen lane and relayed by it: Q1 "Yes", Q2 "Yes", Q3 "the two-hour budget (Kathleen lane's proposal)"), off the priority list and not
  in H9.G's *Needs*. *Done when:* the rows of `tools/helmholtz/ch9-1-matrix.txt` the two-hour campaign leaves out run
  or each closed with a reason, among them the gates' findings that asked CH9.1 for them: the H4 gate's B11 (both FMM3D
  builds on the density cases), B14 and B15 (Laplace at p = 8 and 12 under its defaults beside `lfmm3d`, a sphere's
  surface and the constant density), B16 (CH4.4b's mapping under the default), M16 (W1 constant at kD = 350, 700), M21
  (W2 constant at kD = 750, 1000, the worst box in §9.1's measure, with B24), M22 (W1 constant near kD = 2πn); the H2
  gate's M26 (the volume grid's constant density, real k and Yukawa) and B19 (the constant density's all-target ℓ2);
  the H5 gate's M33 (the grid under complex k) and M18 (real k at 30–40 points per wavelength); A18's and A20's other
  rows; tier 1's kD = 30, 250 and W3 at N = 10⁶, kD = 500, W4 at kD = 1 and 100; the rest of tier 2; tier 6; D1's six ε
  and the four splits on the core rows. Report CH9.1a1's dry-run times (`helmholtz-ch9-1a.md`). *Needs:* CH9.1a2 (for its
  rows), CH9.1b, CH7.6. *Machines:* Kathleen, locust.
- [ ] **H9.G Gate.** `/milestone-gate H9`. *Needs:* every task above but CH9.0c, CH9.0c3, CH9.1a2 and CH9.1d (off the list). On H7.G's two review passes, none of its own (the plan to H9.G, decision 10).

## Architecture and cleanup (HA)

From the architecture pass of the project reviews (`docs/reviews/`; the first,
`docs/reviews/2026-11-12-H6.md` §2, after the H6 gate), by its triage of 2026-11-12
(questions 3 and 6 of #209, the user, 2026-11-12, on #209: "I agree": the section and its IDs as written,
CHA.1 to CHA.3 on the priority list, CHA.7 a *Need* of CH8.1, CHA.6 recommended before
CH7.5d but not a *Need* of it, no issue). Not a milestone: no gate, no issue, and
`/milestone-gate` does not close it; each later review adds to it.

Every task here keeps constraint 1 of the proposal's §2 in its own *Done when*: Laplace's
outputs bit for bit, its benchmarks within D9's spread wherever a host or device path's code
moves, `/verify`'s Laplace protection run. No behaviour or default changes, and a public
item is removed only where the task names it.

- [x] **CHA.1 The spikes out of the workspace.** Review K3, U1. Record: `spikes/README.md`,
  `docs/helmholtz/tasks/CHA.1.md`. All twelve kept, a workspace of their own (`spikes/Cargo.toml`,
  one `spikes/Cargo.lock`, the CubeCL pins repeated, green-kernels, pulp and the `[patch]` moved
  there); the root lock lost 30 packages, no version changed. Signed off 2026-11-19 (the user:
  "Keep all, none archived (Recommended)", "One spikes workspace (Recommended)").
- [x] **CHA.2 `unsafe` enforced.** Review C1. Record: `docs/helmholtz/tasks/CHA.2.md`.
  `[lints.rust] unsafe_code` in each `Cargo.toml` (every target): `forbid` in seven crates,
  tetraleaf-octree included, `deny` in tetraleaf-plan, whose one exception (the example's counting
  allocator) is allowed in its file, named in root CLAUDE.md. `points_to_morton` made safe (1–2 ms
  per 10⁷ points). Signed off 2026-11-19 (the user: at the plan "[lints.rust] per crate
  (Recommended)", "M6, now (Recommended)", "Skip D9 runs (Recommended)"; on #225 "Please go ahead
  with forbid.").
- [x] **CHA.3 The superseded M2L configuration removed.** Review P1. Record:
  `docs/helmholtz/tasks/CHA.3.md`, `docs/design/node-m2l.md` §11. `NodeContext` keeps p and the
  value's bytes; `FmmBuilder::dense_node_budget`, `AUTO_DENSE_*`, `resolve(p)` and `scaling
  --budget` gone; `Auto` the same on all 42 (precision, p) cells. Signed off 2026-11-19 at the
  plan (the user, all four as recommended: "Go ahead", keep `one_rank`, "Drop budget_mb only",
  "Skip D9 runs").
- [ ] **CHA.4 A test-support crate.** Review T1, C3. A small crate without workspace
  dependencies (the generator, the point sets, the error norms, the machine facts) that
  every crate may dev-depend on and tetraleaf-bench depends on in place of tetraleaf-validate
  where that is all it needs. *Done when:* the copies of the generator (41 at the first review,
  52 files at the second, review 2026-11-19) and the copies of
  `relative_l2` (eleven), `plummer` and `cube` replaced where the draws stay the same (checked per
  file by the tests' own fixed values); `workspace-structure.md` has the crate. Also (the H4 gate's second run, the user on #262, 2026-11-25: "Accept all (Recommended)"; review 2026-11-25,
  K9, T1): the device examples' shared helpers (`time` and `warm_up`, byte-identical in three and four
  of `m2l_kernels.rs`, `rotation_kernels.rs`, `gemm_variants.rs`, `translation_kernels.rs`; the spike
  reference constants; `relative_l2`) in one `gpu`-gated module of tetraleaf-validate; the MPI tests'
  `union`, `share` and `union_points` (`mpi_exec.rs`, `helmholtz_common/mod.rs`, `multi_rank.rs`,
  `device_ranks.rs`) in one place.
- [ ] **CHA.5 The Helmholtz builder's measurement settings apart.** Review P2, P5. *Done
  when:* `HelmholtzFmmBuilder` shows the user's settings; the measurement settings
  (`plane_wave_split`, `auto_plane_wave`, `m2l_plane_wave_min_degree`, `m2l_max_degree`,
  `block_budget`, `PlaneWavePrecision::PerLevel`, `pair_calls`) sit behind one hidden
  tuning struct; `plane_wave_reach` and `PlaneWaveRaise::Level` removed if their guard
  tests (CH6.2g, CH6.1h) can keep their checks without them, else kept there; the harness
  and the reports' reproduction scripts still run. Also (review 2026-11-19, P2, P6, P7): the
  settings added since (`empty_boxes`, `near_v`, `near_wx`, `batched_term`, `m2l_block_targets`,
  `rcr_split`, `rcr_budget`, `plane_wave_budget`, `dense_node_budget`, `c_leaf`) sorted the same
  way, the on/off switches of signed-off rules behind the tuning struct; `Plan`'s
  `with_near_rule` and `from_key_types_with_near_rule` folded into the `with_rules` forms;
  `HelmholtzOperator`'s unbuilt state a type that `build_tables` consumes, not a run-time
  `bool`. Also (the H4 gate's triage, the user on #258, 2026-11-24: "Accept all (Recommended)"; review 2026-11-24, P2, P9,
  P10, K6): H4's settings sorted the same way (`diagonal`, `diagonal_build`, `diagonal_costs`,
  `diagonal_budget`, `diagonal_chunk`, `degree_rule`, `v_after_plan`, `v_raised_price`,
  `v_costs`, `m2l_overrides`); `VAfterPlan` removed if CH4.3b2d's guard test keeps its check
  without it, `VRaisedPrice::PerPair` removed, `TransferBuild::Direct` kept as the interpolated
  build's oracle and documented so; `VNear`'s and `WxNear`'s `#[default]` moved to `CostModel`,
  the builder's; one Helmholtz settings parser in `tetraleaf-validate/src` for
  `helmholtz_accuracy`, `helmholtz_boxes` and `helmholtz_fmm3d`. Also (the H4 gate's second run, the user on #262, 2026-11-25: "Accept all (Recommended)"; review 2026-11-25, P12): the
  superseded degree rules (`DegreeRule::CH3_3`, `CH4_3C2`, `CH4_3C3`), used by no library path of
  tetraleaf-exec, and one rule-name parse (now copied in three examples) moved to
  `tetraleaf_validate::helmholtz_calibration`; exec keeps `CALIBRATED` and `gd` (superseded at CHA.5a: the rules stay in
  exec, derived from `CALIBRATED`; the user, 2026-12-15: "Stay in exec, derived (Recommended)"). *Sign-off:* the settings
  removed. Also (the H2 gate's triage, the user, 2026-12-04: "Accept all (Recommended)"; review 2026-12-03, P9, P12, P14, P15, K6): a decision per measurement setting (`VAfterPlan`, not adopted, a removal candidate: about 270 lines of `build` with `Chosen`, and `check_v_after_plan`; `YukawaVPrice::Chosen` kept until CH2.1d3c3 decides); `DegreeRule::CH4_8B` and `CH2_3D1` with the historical rules, the `--rule` parse once; a `helmholtz::rules` submodule for the constants and rule functions (126 flat re-exports); `FromStr` on the setting enums and one settings parser for the harness examples (`helmholtz_accuracy`'s `main` 1,445 lines, 42 flags). Also (the H5 gate's triage, the user, 2026-12-07: "Accept all (Recommended)"; review 2026-12-06, P16, G2): a decision per setting H5 left public (`DampingFactor::RADII`, refuted as a default at CH5.1c2; `ComplexDegrees::{Larger, Tightened}`); `helmholtz_boxes --settings defaults`, the library's every setting as `helmholtz_fmm3d`'s (its pruning is off unless told, the gate's G2). Also (the H5 gate's second run, its triage, the user, 2026-12-08: "Accept all (Recommended)"; review 2026-12-08, P18, P19, P20, B32): `DegreeRule::CALIBRATED` written with literal fields (today `CH2_3D2` with a complex term, itself `CH4_8B` and `CH4_3C3` underneath), the historical rules derived from it or moved, and a decision on `DiagonalTolerance::Fmm`, `DegreeRule::CH5_1B`, `CH5_1B_COMPLEX`, `--diagonal fmm`, `--rule ch5-1b` (keep `DampingFactor::RADII` at least as a test setting: `check_diagonal_range` needs it); `HelmholtzOperator`'s term setters and defaults against the builder's (`with_plane_wave_complex_term` re-selects the form's tables); one `build(…, parts, Option<&TableStore<T>>)` per Helmholtz table family in place of `build_on`/`build_by`/`build_in` at eight sites; a harness launch whose build fails exits non-zero (CH2.2b1's W3 at 5·10⁸ points exited 0), and W3's default N stated against §9.1's 10⁶. Also (review 2026-12-14, P2, K6): the builder's H8 settings among the measurement and oracle settings (`work_cut`, `GlobalAssignment::Shared`, `NodeTables::PerRank`, the node budgets); the harness's one flags-to-`Case` parser for `helmholtz_accuracy` and `helmholtz_boxes`. Its H5 gate's second run's P18 and P19 parts (`CALIBRATED` in literals, the decisions on `Fmm`, `CH5_1B`, `CH5_1B_COMPLEX`, the two flags, the operator's defaults) split off as CHA.5a on 2026-12-15 and done there; P19's `with_plane_wave_complex_term` went at CHA.7f. The rest split on 2026-12-15 into CHA.5b–f below (the user: "Split b–f, b first (Recommended)"); this line is ticked with the last of them.
- [x] **CHA.5a The default degree rule in literals; the superseded items kept and marked.** Split from CHA.5 on
  2026-12-15 (review 2026-12-08, P18, P19). Record `docs/helmholtz/tasks/CHA.5a.md`. `CALIBRATED` and `CH5_4B_COMPLEX` in
  literals, the history derived from them, every named rule pinned to `main`'s fields; `DiagonalTolerance`'s `Default`
  `Level`; the five superseded items and the operator's own defaults documented. *Sign-off:* the user, 2026-12-15: "Keep,
  marked (Recommended)", "Keep, fix #[default] (Recommended)", "Stay in exec, derived (Recommended)".
- [x] **CHA.5b The measurement settings decided.** Split from CHA.5 on 2026-12-15 (review 2026-11-12, P2; 2026-11-24,
  P9, P10; 2026-12-03, P9; 2026-12-06, P16). Record `docs/helmholtz/tasks/CHA.5b.md`. The plane-wave reach,
  `VAfterPlan::{TakenLevels, AllLevels}` and `VLevelM2l` removed; `PlaneWaveRaise::Level`, `VRaisedPrice::PerPair` with
  `VAfterPlan::RaisedLevels`, `DampingFactor::RADII`, `ComplexDegrees::{Larger, Tightened}`, `YukawaVPrice::Chosen` and
  `TransferBuild::Direct` kept and documented; `VNear`'s and `WxNear`'s `Default` `CostModel`; outputs bit for bit.
  *Sign-off:* the user, 2026-12-15: "Remove (Recommended)", "Remove the two (Recommended)", "Keep, marked (Recommended)".
- [x] **CHA.5c The builder's tuning struct.** Split from CHA.5 on 2026-12-15 (review 2026-11-12, P2, P5; 2026-11-19, P2,
  P6, P7; 2026-11-24, P2; 2026-12-14, P2). Record `docs/helmholtz/tasks/CHA.5c.md`. The builder keeps 16 user setters; 48
  measurement, oracle, H8 and rule settings on the hidden `HelmholtzTuning`, set by `tune(|t| …)` or `tuning(t)`; outputs
  bit for bit. *Sign-off:* the user, 2026-12-15: "Closure over setters (Recommended)"; 2026-12-16: "Problem, resources,
  method (Recommended)".
- [x] **CHA.5d The harness's one settings parser.** Split from CHA.5 on 2026-12-15 (review 2026-11-24, P10, K6;
  2026-12-03, P15, K6; 2026-12-06, G2; 2026-12-08, B32; 2026-12-14, K6). Record `docs/helmholtz/tasks/CHA.5d.md`.
  `FromStr` on 14 Helmholtz setting enums (`helmholtz/names.rs`); `tetraleaf_validate::helmholtz_flags` the three
  examples' one parser (the `--rule` parse once; an unnamed setting the base case's), `helmholtz_boxes --settings
  defaults`, a failed run exits 1, W3's N stated; 91 command lines' rows the same as `main`'s (`tools/helmholtz/cha-5d-ab.py`).
- [x] **CHA.5e The Helmholtz module's layout.** Split from CHA.5 on 2026-12-15 (review 2026-11-19, P7; 2026-12-03,
  P14; 2026-12-08, P20). Record `docs/helmholtz/tasks/CHA.5e.md`. `helmholtz::rules` (the leaf rule's two items defined there,
  78 constants and rule functions re-exported; the flat re-exports types alone); one `build(…, parts, store)` per table family
  (`PlaneWaveM2l` and `set_m2l_blocks` too); `HelmholtzOperator<T, Unbuilt>` consumed by `build_tables`; the tables'
  hashes and 27 harness command lines the same as `main`'s.
- [ ] **CHA.5f `Plan`'s near-rule forms folded.** Split from CHA.5 on 2026-12-15 (review 2026-11-19, P6). *Done when:*
  `Plan`'s `with_near_rule` and `from_key_types_with_near_rule` folded into the `with_rules` forms (`tetraleaf-plan`'s
  interface; constraint 1: Laplace's outputs bit for bit, D9 on locust and Kathleen). *Needs:* CHA.5e. *Machines:*
  locust, Kathleen. *Sign-off:* the user, 2026-12-15: "Include, last, with D9 (Recommended)".
- [ ] **CHA.6 One plane-wave M2L traversal.** Review L2. The slot table, the parent runs
  and the split by child of `operator_plane_wave.rs` and
  `helmholtz/operator_plane_wave.rs` in `driver.rs`, generic over a small kernel trait
  (outgoing, merge for the parent, convert for the child), as `HostKernel` is. *Done when:*
  both operators bit for bit; Laplace within D9 on the three machines; the two split
  thresholds (a quarter, a half) kept as each operator's own constant, or unified by a
  measurement. Recommended before CH7.5d, which restates the traversal on the device
  either way. Also (the H4 gate's triage, the user on #258, 2026-11-24: "Accept all (Recommended)"; review 2026-11-24, L2): one
  slot map (the level's distinct sources to slots) and one chunk budget (bound, peak) for the
  three chunked Helmholtz M2L buffers (`PlaneBuffer`, `RcrBuffer`, `DiagonalBuffer`). Also (the H5 gate's triage, the user, 2026-12-07: "Accept all (Recommended)";
  review 2026-12-06, L2): the third traversal, `device.rs`'s `plane_wave_parents`. Also (the H5 gate's second run, its triage, the user, 2026-12-08: "Accept all (Recommended)"; review 2026-12-08, B31): D9's report also states when the two sides' ranges do not overlap (CH6.2i: every branch run 1.1 % slower than every `main` run, within the spread).
  *Machines:* locust, Kathleen. Also (review 2026-12-14, B33): Kathleen's D9 against a fixed anchor commit at the next gate, or read on aligned builds, after three placements accepted in a row (CHA.7c, CH8.1d, CH8.6a).
- [ ] **CHA.7 One distributed build for both facades.** Review L1, L3. The steps of
  `FmmBuilder::build` (the settings' agreement, the node split, the plan, the near rule and
  the second cut, the routing by node, the evaluator, the timings) in `pipeline`, behind a
  crate-private trait the two builders implement; `ExecOperator`'s kind and stage timings
  generic over the operator. *Done when:* Laplace bit for bit and within D9; `HelmholtzFmm`
  routes by node (`Evaluator::with_routing` with the node of its `split_shared`), with the
  work-weighted cut and the timings, rank-invariant as before; what CH8.1 still has to add
  listed. Also (review 2026-11-19, L1, P8): the Helmholtz builder's second cost model
  (`VCosts`, `WxCosts`) beside `cost.rs`, and its copies of `agree`, `Calls` and `delegate!`;
  `kind_times`' literal indices replaced by an operator kind. Split into lettered sub-tasks
  before it starts (split on 2026-12-10 into CHA.7b–f, the user: "b–f as proposed (Recommended)"). Also (review 2026-11-24, L1): since H4 `HelmholtzFmmBuilder::build` is 680
  lines with 17 collectives, builds its plan once on a shared index with the empty-box, V and
  W/X rules, where Laplace builds it up to three times without them. *Machines:* locust, Kathleen. Also (the H2 gate's triage, the user, 2026-12-04: "Accept all (Recommended)"; review 2026-12-03, L11): one per-(level, kind) timing wrapper over any `FmmOperator`, Helmholtz's first (its `kind_times` by literal index, `m2l_times`, `p2p_times`, `plane_wave_times`, `diagonal_times`), Laplace's `KindTiming` untouched. Also (the H5 gate's second run, its triage, the user, 2026-12-08: "Accept all (Recommended)"; review 2026-12-08, L12): the level tolerance ε_l computed once (`Degrees::resolve_with` returns it with the degrees) and handed to the operator in one setter, in place of `degree_for`'s and `operator::term_tolerance`'s two derivations; until then a test holds the two equal. Also (CHA.7a's plan, the user, 2026-12-08: "Defer the merge to CHA.7 (Recommended)"): `pipeline::agree` and the Helmholtz builder's `agree` one (generic over the error), and the Helmholtz `Calls` and its `delegate!` merged with `ExecOperator`'s, under constraint 1 with D9's runs.
- [x] **CHA.7a The Helmholtz build's steps named.** Review 2026-11-24, L1; 2026-12-03, L1, C12. Done as CHA.7a1
  (the cost models and the V rule moved out) and CHA.7a2 (`build`'s steps in `helmholtz/fmm/build.rs`, not
  `pipeline.rs`: the user, 2026-12-08, "helmholtz/fmm/build.rs (Recommended)"); the merge of `agree`, `Calls` and
  `delegate!` with Laplace's is CHA.7's (the user, 2026-12-08: "Defer the merge to CHA.7 (Recommended)").
- [x] **CHA.7a1 The Helmholtz cost models and V rule out of `helmholtz/fmm.rs`.** Review 2026-12-03, C12.
  Record: `docs/helmholtz/tasks/CHA.7a1.md`. 551 lines moved to `helmholtz/costs.rs` (the cost structs,
  constants and crossovers, re-exported) and `helmholtz/near.rs` (`leaf_v_shapes`, `PlanBuffers`, `v_rule`,
  `v_group`), text unchanged (`tools/helmholtz/cha-7a1-check.py`); `fmm.rs` 3,472 → 2,927 lines; rustdoc's items the same.
- [x] **CHA.7a2 `HelmholtzFmmBuilder::build` in named steps.** Record: `docs/helmholtz/tasks/CHA.7a2.md`. Eleven
  crate-private steps in `helmholtz/fmm/build.rs`, `build` 923 → 129 lines; every Helmholtz output bit for bit (the
  MPI list at 2 and 4 ranks; `helmholtz_accuracy`'s checksums against `main`'s binary on the M6 and Kathleen, job 689757).
- [x] **CHA.7b The Helmholtz FMM routes by node.** Record: `docs/helmholtz/tasks/CHA.7b.md`. `HelmholtzFmmBuilder::
  multipole_routing` (Laplace's tree and node by default, `Direct` the oracle), `exchange_traffic` one function with
  `Fmm`'s (the user, 2026-12-10: "Share Fmm's body (Recommended)"); `check_routing` bit for bit at 1–6 ranks (M6) and
  2 × 40 (Kathleen 690253), the node asserted. Split from CHA.7 on 2026-12-10 (the user: "b–f as proposed (Recommended)").
- [x] **CHA.7c One timing wrapper and one operator wrapper.** Review 2026-12-03, L11. Record:
  `docs/helmholtz/tasks/CHA.7c.md`; report `tetraleaf-validate/results/helmholtz-cha-7c.md`. `kinds::Timed` the one
  per-(level, kind) timer of both FMMs (`ExecOperator` = `Timed<Engine<T>>`, `HelmholtzFmm::kind_timings`), `operator_enum!`
  for `Engine` and `Calls`, one `pipeline::agree`; the operator's `kind_times`, `m2l_times`, `p2p_times` removed (the user,
  2026-12-10: "Remove (Recommended)"). Every output bit for bit (checksums against `main`'s binary on the M6 and
  Kathleen 690419); D9 on locust and Kathleen (the M6 skipped, the user) within noise but one Rotation row each, code
  placement by aligned builds (the user, 2026-12-11: "decision as recommended").
- [ ] **CHA.7d A Helmholtz cost model per level and kind.** Split from CHA.7 on 2026-12-10. Review 2026-12-03, L10.
  Split on 2026-12-11 into CHA.7d1 and CHA.7d2 (the user: "d1/d2 as proposed (Recommended)"); CHA.7d3 and CHA.7d4
  added at CHA.7d2; CHA.7d5 at CHA.7d3.
- [x] **CHA.7d1 The work counts per level and kind.** Record: `docs/helmholtz/tasks/CHA.7d1.md`. `cost::level_counts`
  (one row visitor with Laplace's block counts, the same counts), `Fmm::level_counts`, `HelmholtzFmm::level_counts`; the near
  rules' costs in `cost/helmholtz.rs` (the user, 2026-12-11: "cost/helmholtz.rs (Recommended)"); `helmholtz_accuracy --work`
  (per rank and (level, kind), the per-run fit). Laplace bit for bit, no D9 runs (the user: "No D9 runs (Recommended)").
- [x] **CHA.7d2 The Helmholtz cost model's constants.** Report `tetraleaf-validate/results/helmholtz-cha-7d2.md`;
  record `docs/helmholtz/tasks/CHA.7d2.md`. `HelmholtzCosts` (x86, NEON; 29 constants of forms in q per level and M2L
  family), `HelmholtzFmm::level_costs`; fitted on W1 kD = 50, 200, 1000, W3 kD = 500, Batched and Dense at kD = 100.
  Held out: AVX-512 40 × 1 within 5–9 % per rank (max over mean +0.04–0.07); 2 × 40 13–28 %; NEON 8–12 % (kD = 500),
  25 % (kD = 100); AVX2 26 % (its P2P), Batched, Dense 12–44 %. *Sign-off:* signed off 2026-12-11: "Q1-4 as
  recommended" (PR #329: a refit, CHA.7d3, before CHA.7e; AVX2 a class of its own in CHA.7d3; Yukawa on the complex
  path's constants until CHA.7d4).
- [x] **CHA.7d3 The cost model's forms refitted.** Report `tetraleaf-validate/results/helmholtz-cha-7d3.md`; record
  `docs/helmholtz/tasks/CHA.7d3.md`. Translations above a degree (h max(0, Q³ − K³), K = 118–130; x86's `top` M2M too),
  the diagonal and matrix families' steps (q ≥ 90; q ≥ 18), Batched per call on x86, AVX2 its own class
  (`HELMHOLTZ_COSTS_AVX2`). Held out (W1 kD = 300, 700): AVX-512 and AVX2 40 × 1 within 4–8 % (defaults, Batched; one
  launch 10.9 %); outside NEON 13–17 %, Dense 9–24 %, 2 × 40 13–19 %. *Sign-off:* signed off 2026-12-11: "Q1-3 as
  recommended" (PR #330: the model CHA.7e's input with its deviations stated; CHA.7d5 off the list; Dense and 2 × 40
  the model's stated limits).
- [ ] **CHA.7d4 Yukawa's cost model constants.** Added at CHA.7d2 (question 4 of PR #329, signed off 2026-12-11: "Q1-4
  as recommended"), off the priority list and not in H8.G's *Needs*: until it, Yukawa (real RCR, real waves) takes the
  complex path's `HelmholtzCosts`, unmeasured. *Done when:* Yukawa's constants fitted per class on W1 at fixed N
  (`w1:<n>`, `--kd 0 --kim κ`) and verified held out as CHA.7d2, or the complex path's kept with the deviation
  stated. *Needs:* CHA.7d3. *Machines:* Kathleen, locust.
- [ ] **CHA.7d5 NEON's small diagonal levels in the cost model.** Added at CHA.7d3 (its report §4, question 2 of PR #330,
  signed off 2026-12-11: "Q1-3 as recommended"), off the priority list and not in H8.G's *Needs*: on locust a diagonal pair costs about 11 q² ns less on levels
  whose signatures per node (boxes with a V row × q²) stay below about 1.7 × 10⁶ values (the L3), at every q: kD = 300's
  M2L modelled 1.21 of the measured, kD ≤ 200's 1.5–1.6. *Done when:* the term fitted (CHA.7d3's `diagonal_cache`, with the
  case weights compared) and verified held out on W1 at kD where the levels cross it, or the deviation kept and stated.
  *Needs:* CHA.7d3. *Machines:* locust.
- [x] **CHA.7e The work-weighted cut in the Helmholtz build.** Split from CHA.7 on 2026-12-10. The steps of
  `FmmBuilder::build` that both builders run (the counts before the points move, the plan, the second cut and its
  plan, the routing by node) in `pipeline`, behind a crate-private trait the two builders implement; the Helmholtz
  build's counts taken before the routes (`cost::leaf_point_counts`), its plan rules on the cut's octree,
  `HelmholtzFmmBuilder::work_cut` with CHA.7d's model. *Done when:* Laplace bit for bit and within D9; every Helmholtz
  output bit for bit the one-rank FMM's at 1–4 ranks (CI) and invariant at 80 against 40, 20, 10 ranks on Kathleen; the
  busiest rank's modelled and measured compute against the cut by points (W1, kD = 500); a default proposed; what CH8.1
  still has to add listed. *Needs:* CHA.7d2, CHA.7d3 (PR #329's question 2, signed off 2026-12-11).
  *Machines:* Kathleen, locust. *Sign-off:* the default. Split on 2026-12-11 into CHA.7e1 and CHA.7e2 (the user:
  "e1/e2 as proposed (Recommended)").
- [x] **CHA.7e1 The shared cut steps; the Helmholtz counts before the routes.** `pipeline::cut_plan` (`PointCounts`,
  the trait `CutPlan`) under both builders; the Helmholtz counts by key before the routes, the routes after the plan;
  Laplace and Helmholtz bit for bit `main`'s and one rank's, no D9 runs (the user: "No D9 runs (Recommended)"). Record
  `docs/helmholtz/tasks/CHA.7e1.md`.
- [x] **CHA.7e2 `HelmholtzFmmBuilder::work_cut` with CHA.7d's model.** Report `tetraleaf-validate/results/helmholtz-cha-7e2.md`;
  record `docs/helmholtz/tasks/CHA.7e2.md`. Weights by the model of `planned_level_work`; bit for bit at 1–6 ranks and 80 against
  40, 20, 10 (W1 kD = 500); busiest rank's compute −2.4 % AVX-512, −3.4 % AVX2 (2 × 40), −1.8 % NEON (72 × 1); default off
  by the plan's reading. *Sign-off:* signed off 2026-12-12: "Q1 and Q2 as recommended" (PR #332: off; decided again in CH8.2).
- [x] **CHA.7f The level tolerance once.** Review 2026-12-08, L12. Record `docs/helmholtz/tasks/CHA.7f.md`. ε_l derived once,
  `DegreeRule::level_tolerance` (`Degrees::resolve_levels`, `LevelTolerances`), handed to the operator by its one setter
  `with_level_tolerances` (the two term setters removed); every output bit for bit `main`'s (checksums, 8,760 cells, M6).
- [ ] **CHA.8 The large files of tetraleaf-exec split.** Review C2, K4, T2, U2. `device.rs`
  into modules and `DeviceOperator::new` into staged constructors; `fmm.rs`'s option enums
  and report types into submodules; `tests/mpi_exec.rs` into `tests/mpi_exec/main.rs` with
  one module per scenario, and the same for `tetraleaf-exec/tests/helmholtz_fmm.rs` and
  `tetraleaf-plan/tests/mpi_regressions.rs` (review 2026-11-19, T2), `helmholtz_fmm.rs` first
  (review 2026-11-24, T2: 4,826 lines, one `#[test]`). Moves only. *Done when:* bit for bit; within D9 with the
  placement checked (`-align-loops=64` where a time moves); one PR per file.
  *Machines:* locust, Kathleen. Also (the H2 gate's triage, the user, 2026-12-04: "Accept all (Recommended)"; review 2026-12-03, T2): `helmholtz_fmm.rs` split off as CHA.8a (6,979 lines at H2.G). Also (the H5 gate's triage, the user, 2026-12-07: "Accept all (Recommended)"; review 2026-12-06, C2, K4): `DeviceOperator::new` in two phases; `mpi_exec.rs` and `mpi_regressions.rs` on CHA.8a's pattern, with one `Tally` for the scenarios' counts. Also (the H5 gate's second run, its triage, the user, 2026-12-08: "Accept all (Recommended)"; review 2026-12-08, C14, T10): `tetraleaf-kernels/src/translate.rs` (3,910 lines) and `tetraleaf-octree/src/octree/implementation.rs` (3,382) into submodules by heading, moves only; `checks.rs`'s `check` (direct sum, 2 threads, one rank) once more per Helmholtz scenario family under `HelmholtzFmmBuilder::new` with only the tree named (`default_builder` names eight pre-default settings), its test time measured at opt-level 1. Also (review 2026-12-14, C18, T10, T11): the device plumbing both device operators share (`Link`, `point_offsets`, `source_kind`, `same_type`, the region fetch and send) in one module, Laplace's device outputs bit for bit and D9 on locust; `default_builder` no longer pinning `NodeTables::PerRank`; `mpi_regressions.rs` and `mpi_exec.rs` as directories of modules.
- [x] **CHA.8a `tests/helmholtz_fmm.rs` split.** Review 2026-12-03, T2. Record: `docs/helmholtz/tasks/CHA.8a.md`.
  6,979 lines in one `#[test]` to four MPI executables (core 648 lines, M2L 1,994, near 857, Yukawa 1,490)
  over `tests/helmholtz_common/` (2,185); moves only (`tools/helmholtz/cha-8a-check.py`: 101 items, 75
  statements, the same 282 printed lines); in the MPI list and the CLAUDE.md files. Q1 (the user,
  2026-12-04: "Q1 as recommended"): `run-tests-rustfft` runs `helmholtz_m2l` alone, the one with `check_phi_step`.
- [ ] **CHA.9 Documentation of what is, not of how it came.** Review K1, L4. *Done when:*
  the rustdoc of public items says what the item does and why its default is what it is,
  the history in `progress.md` and the phase documents; each crate CLAUDE.md cut to its
  rules and checks (the time rule of `tetraleaf-exec/CLAUDE.md` restated to what holds);
  `docs/design/workspace-structure.md` has the Helmholtz modules; the crate descriptions
  and `tetraleaf-exec/src/lib.rs` name Helmholtz; `laplace-fmm-plan.md` §2.5's 0.76ᵖ named as
  the M2L's ratio (M10). Also (review 2026-11-19, C4): `tetraleaf-ref/CLAUDE.md` and
  `tetraleaf-exec/CLAUDE.md` record as a decision that the host FMM's leaf operators call
  `tetraleaf-ref`'s per point (no second trusted path there; a change to the oracle moves the
  FMM's times). Also (the H4 gate's triage, the user on #258, 2026-11-24: "Accept all (Recommended)"; review 2026-11-24, K1, C9,
  M17): tetraleaf-exec first (its CLAUDE.md of 1,538 lines, `lib.rs`'s "the Laplace FMM");
  `workspace-structure.md`'s graph with the exec → ref and exec → math edges; the device path's
  downcast (`device.rs`, `Box<dyn Any>`) recorded as the one place; the proposal's §3.6 table
  with §3.5's current degrees (128, 70, 40). Comments and documents only, one crate per PR. Also (the H2 gate's triage, the user, 2026-12-04: "Accept all (Recommended)"; review 2026-12-03, K11, C9, C13): the CLAUDE.md part split off as CHA.9a, on the priority list; the φ step's `TypeId` downcast (`operator_phi.rs`) recorded beside the device's; the manifests' descriptions of tables, exec and ref naming Helmholtz; `helmholtz/fmm.rs`'s "Not yet: … the near rule … and table caches" corrected. Also (CHA.9a3's
  self-review): `tetraleaf-tables/src/lib.rs` names the Helmholtz submodules in "Contents" (store,
  range, dense, batched, classes, diagonal, leaf, plane_wave), its `helmholtz` entry says "to rounding"
  for RCR (not "bit for bit", `helmholtz.rs`'s module docs), and its "Serial and deterministic" names
  the builds in parts (CH4.0h). Also (the H5 gate's triage, the user, 2026-12-07: "Accept all (Recommended)"; review 2026-12-06, C9, P17, K13, M31, G3): C9's third
  instance (`TableStores::of`) and one private helper for the three; `lib.rs` documents the two facades' shapes,
  the API decision with CH9.1; tetraleaf-ref's and tetraleaf-kernels' CLAUDE.md cut to their rules; the proposal's
  §3.6 table (p_l 131, 72, 41, 25) against §3.5's (129, 71, 41, 26); `helmholtz/fmm.rs`'s build step 4 (lines
  20–21, "no near rule") restated to what holds (CHA.9a1's follow-up). Also (the H5 gate's second run, its triage, the user, 2026-12-08: "Accept all (Recommended)"; review 2026-12-08, C15, M34): tetraleaf-ref's CLAUDE.md records `DAMPING_FACTORED_FROM` (two forms joined at Im z = 600 to keep the old bits below it; one form at the next recalibration that moves the bits anyway); the reports' stale figures of M34 (CH5.4b2 §0 and §7's "3 NEON runs", five cases with CH5.4b1 §7; CH2.2b1 §0's 0.24×, 0.26 in its table). Also (review 2026-12-14, C16, C17, K15, M37): `docs/design/workspace-structure.md` as built (`tetraleaf-node`, the Helmholtz modules, the graph, §5.1); one exec-private sealed precision trait in place of the `TypeId` chains; plan's and kernels' CLAUDE.md cut to their rules with a size check; the census names the families of level 2's tables.
- [x] **CHA.9a The crate CLAUDE.md files cut to their rules.** Done with CHA.9a1–a3 (review 2026-12-03,
  K11: exec's, validate's and tables' files, each its rules and checks, every old paragraph traced in its
  PR). Added at H2.G (the user, 2026-12-04: "As above + CHA.8a"); split on 2026-12-04.
- [x] **CHA.9a1 tetraleaf-exec's CLAUDE.md.** Record: `docs/helmholtz/tasks/CHA.9a1.md`. 1,915 lines
  (167 KB) to 356 (29 KB): the rules by path, one line per feature (module docs, record, checks), the
  full text at `git show 31163a28:tetraleaf-exec/CLAUDE.md`; the PR's table traces every paragraph, one
  obsolete rule dropped (the old tetraleaf-plan API).
- [x] **CHA.9a2 tetraleaf-validate's CLAUDE.md.** Record: `docs/helmholtz/tasks/CHA.9a2.md`. 1,027
  lines (about 80 KB) to 194 (15 KB): the rules (ranks, the Helmholtz harness's `Case::new` and
  `Case::defaults`, reports and scripts), one line per feature; the full text at `git show
  340c8665:tetraleaf-validate/CLAUDE.md`; the PR's table traces every paragraph.
- [x] **CHA.9a3 tetraleaf-tables' CLAUDE.md.** Record: `docs/helmholtz/tasks/CHA.9a3.md`. 522 lines
  (about 45 KB) to 223 (18 KB): the rules (from the oracle and the four exceptions, keys and the store,
  order of operations and bits, layout, rules that restate another), one line per feature; the full text
  at `git show c5331c30:tetraleaf-tables/CLAUDE.md`; the PR's table traces every paragraph.
- [ ] **CHA.10 Housekeeping.** Review K2, U3. *Done when:* the one-off scripts of
  `tools/helmholtz/` and the task-named cases of `tools/scaling/run.sh` are apart from the
  living tools, each report's reproduction line still valid; `tetraleaf-octree/Cargo.toml` takes its
  versions from `[workspace.dependencies]` (the migration the root CLAUDE.md leaves open;
  *Sign-off*) and points at the GitHub repository; its unused features removed if no
  example or test names them (`battleship` is empty). Also (review 2026-11-19, K2, K5): a
  shared `tools/helmholtz/common.py` for new report scripts (the `*-tables.py` define `cells`
  11 times), the old ones left; `approx` dropped from `[workspace.dependencies]`, which no
  member uses, and from the two CLAUDE.md files that allow it. Also (the H4 gate's triage,
  the user on #258, 2026-11-24: "Accept all (Recommended)"; review 2026-11-24, K2, K7, U6): `common.py` first, before the other
  housekeeping (69 scripts and 12,232 lines, fourteen `*-tables.py` defining `cells`); `mpi`'s
  `complex` feature in `tetraleaf-plan/Cargo.toml` dropped if nothing needs it; the crate
  descriptions naming Helmholtz; `tetraleaf-validate/Cargo.toml`'s `[[example]]` list complete
  (ten examples are auto-discovered). Also (the H4 gate's second run, the user on #262, 2026-11-25: "Accept all (Recommended)"; review 2026-11-25, C11, P13, U7, K7): `common.py` split off
  as CHA.10a; in tetraleaf-octree the empty `types` module, the `battleship` feature and the
  unreferenced `_test_sphere.vtk` removed, `tools` (a test key generator, the library's only use of
  `rand` and `rand_chacha`) behind `cfg(test)` or a feature; `Plan`'s constructors cut to `new`,
  `with_rules`, `with_rules_on` and `from_key_types_with_rules` (beside CHA.5's fold);
  `run-dependency-checks.yml` given a `timeout-minutes`, `submodules: "true"` dropped from it and
  `run-examples.yml` (no `.gitmodules`), `run-examples.yml` installing through `apt-install.sh`. Also (the H2 gate's triage, the user, 2026-12-04: "Accept all (Recommended)"; review 2026-12-03, K12): `run-mpi-tests.sh build <list>` refuses a list path outside `target/` (a list with local paths was committed at the root by CH4.9b2 and deleted at H2.G). Also (the H5 gate's triage, the user, 2026-12-07: "Accept all (Recommended)"; review 2026-12-06, P10, U8): `ComplexDegrees`' default variant (`RealPart`, while the builder's rule is `Scaled`); `helmholtz::C_LEAF` (`helmholtz::rules::C_LEAF` since CHA.5e) renamed or made the tests'; the device graph's licences (tetraleaf-kernels, which `deny.toml` excludes) checked or stated unchecked. Also (the H5 gate's second run, its triage, the user, 2026-12-08: "Accept all (Recommended)"; review 2026-12-08, B27, K14, U11): the tables scripts (`tools/helmholtz/common.py`) name each "all targets" column's reference (every point, or above `--full-max` the samples plus two random targets per box); `tetraleaf-octree/find_examples.py`, the four tracked CSV files of `spikes/truncation/results/`, `workspace-structure.md` §5.2 and §6; `submodules: "true"` in `run-tests.yml` (no `.gitmodules`) and one composite action for the four jobs' package steps. Also (CHA.7a2): `helmholtz_accuracy`'s oracle lines (`eprintln!`) each in one write, as `helmholtz_fmm3d`'s `log_line!` (CH5.3): Open MPI 5's launcher on the M6 spliced them into stdout's tables in 7 of the 18 outputs CHA.7a2's checksum runs compared on the M6 (`tools/helmholtz/cha-7a2-runs.sh` keeps the ranks' stderr apart meanwhile). Also (review 2026-12-14, L14, P21, K16, T12, U12): `frame_centre`/`frame_ratio` once; `helmholtz/fmm.rs`'s "Not yet" line; `tetraleaf-octree/_test_sphere.vtk`; a check that every MPI test executable is listed or named one-rank; a check that the spikes' CubeCL pins equal the root's.
- [x] **CHA.10a The report scripts' shared module.** Review 2026-11-25, K2. Record:
  `docs/helmholtz/tasks/CHA.10a.md`. `tools/helmholtz/common.py` (`cells`, `tables`, the parsers of
  `helmholtz_accuracy`, `helmholtz_boxes` and `helmholtz_fmm3d compare`, `gmean`; a `selftest`),
  Python 3.9 standard library; `ch4-8b-tables.py` on it, its 34 outputs byte-identical; `/next-task`
  sends new report scripts to it. The old scripts left as they are.
- [x] **CHA.11 The Helmholtz wave levels in one place.** Review 2026-11-19, L1. Record:
  `docs/helmholtz/tasks/CHA.11.md`. `operator::wave_levels` chooses the levels with waves for
  `select_tables` and `HelmholtzFmmBuilder::build`; the restatement, its assert and the second
  f64 gate gone. Bit for bit on 348 `helmholtz_accuracy` rows and the MPI list. It also makes
  named precisions with the V rule run where a level lies outside the quadrature's tables, which
  panicked on `main` (#233's question 1; the user, 2026-11-19: "Accept as recommended"). H4's
  diagonal-form choice per level goes in the same place.
- [ ] **CHA.12 One entry-point macro set in tetraleaf-simd.** Review 2026-11-19, L5. The eleven
  macros that `arch/avx2.rs`, `avx512.rs` and `neon.rs` each define after their `Simd` impls
  (about 670 lines each, about 140 differing) once in `arch/mod.rs`, taking the token, the
  `target_feature` literal and the block constants. *Done when:* every kernel bit for bit on
  both architectures (CI's x86_64 and arm64 jobs); D9's protocol on the three machines
  (code placement). *Machines:* locust, Kathleen.
- [x] **CHA.13 The machine-class constants in one place.** Review 2026-11-24, C8; 2026-12-03, C8, L10; 2026-12-14, L13.
  Record `docs/helmholtz/tasks/CHA.13.md`. `helmholtz/machine.rs`: one `MachineClass::of(isa)` and one table per class
  for every class-chosen constant, partitions pinned (`tests/helmholtz/machine.rs`), every output bit for bit `main`'s;
  the two cost models' diagonal-over-RCR prices related by a test (they differ 1.4–4.2×, CHA.13a).
- [ ] **CHA.13a The two cost models' diagonal pair.** Added at CHA.13 (its record, "Results"), off the priority list
  and not in H9.G's *Needs*. The time rule (`DiagonalCosts`) prices a diagonal pair at 0.09–0.26 of an RCR pair, the
  cut's model (`HelmholtzCosts`) at 0.16–0.43, up to 4.2× more on x86 from its step at q ≥ 90. *Done when:* the step's
  cause found and the time rule refitted on it, or the difference kept and stated as two measures; the
  `the_two_models_price_the_pairs_alike` band moved with the record. *Needs:* CHA.13. *Machines:* Kathleen, locust.
- [ ] **CHA.14 The octree's neighbour map built on first use.** Added at the H4 gate's second run
  (the user on #262, 2026-11-25: "Accept all (Recommended)"; review 2026-11-25, C10).
  `Octree::new` and `repartition` (`tetraleaf-octree/src/octree.rs:629`, `:797`) build
  `compute_neighbours`' `HashMap<MortonKey, Vec<MortonKey>>` (up to 26 keys per key), which no
  product crate reads (tetraleaf-plan builds its lists from `all_keys()`). First measure its time and
  memory at N = 10⁶ and 10⁸ (Kathleen, the octree's build by part); if it pays, build it on the first
  `neighbour_map()` call (`OnceLock`) or behind an option the FMM leaves off. *Done when:* the
  measurement reported; if changed, Laplace's and Helmholtz's outputs bit for bit on host and P ranks
  (constraint 1) and the octree's examples and tests unchanged in what they check. *Needs:* none.
  *Machines:* Kathleen.
- [x] **CHA.15 One toolchain, the device harnesses type-checked, the harness defaults held under damping.** Review
  2026-12-08, U9, U10, T9. Record: `docs/helmholtz/tasks/CHA.15.md`. A root `rust-toolchain.toml` at 1.99.0 that every CI job,
  both `env.sh` and the M6 read (bump procedure in root `CLAUDE.md`); `run-tests-kernels` type-checks validate and bench with
  `cpu`; `check_defaults` also at 100 + 10i, 60 + 300i and Yukawa κD = 300, each shown to reach its setting on NEON and under
  x86's leaf size and costs. Signed off 2026-12-08 at the plan (the user: "1.99.0 (Recommended)").
- [x] **CHA.16 `helmholtz_node`'s debug time.** Record `docs/helmholtz/tasks/CHA.16.md`. The one-rank opt-level-0 run
  141.5 → 41.1 s on the M6. At opt-level 0 (`cfg(tetraleaf_unoptimized)`, set by tetraleaf-exec's new build script) five
  diagonal-scenario cases are left to the opt-level-1 runs (CI, Kathleen), each named; every case still runs at
  opt-level 1.
- [x] **CHA.17 dps31 as a CUDA test machine.** Added 2026-12-12 (the user: "Do the dps31 setup a small task on its own").
  Record: `docs/helmholtz/tasks/CHA.17.md`; machine record `tools/dps31/machine.md`. `tools/dps31/` (Spack v1.2.2, 54
  locked specs with Open MPI 5.0.10, OpenBLAS 0.3.33, FFTW 3.3.11, CUDA 12.6.3 / `CUDARC_CUDA_VERSION=12060`, Rust 1.99.0
  with default x86_64 linker, all under `/local/betcke`, correctness only) and `CLAUDE.md` updates; `tetraleaf-kernels`
  CPU + CUDA (`--include-ignored`), `tetraleaf-exec` CUDA (default + `--ignored`), MPI 2 and 4 ranks (34/34), workspace
  Clippy, and `tools/fftw/probe.sh` all passed on `dps31`. One approved test-only fix (`tetraleaf-exec/tests/operator/device_leaf.rs`,
  the user 2026-12-13) sizes the leaf layout per degree for sm_86's 101,376 B shared memory.
- [x] **CHA.18 `helmholtz_m2l` above four ranks per node.** Added at CH8.1b. `check_table_store` counts the cold build's
  parts over the node under the tables per node (a rank's share may be empty); `helmholtz_m2l` passed at 8 and 80 ranks
  (Kathleen 691339) and the whole MPI list at 1–80 (691338, 85 of 85); `mpi.sbatch` and `correctness.sbatch`'s `mpi` build
  at CI's opt-level 1 into `target/opt1`, RUN_TIMEOUT 900 s kept (slowest launch 250.5 s), `mpi.sbatch` 1 h 30; the gate
  run submits the part `mpi` alone in `test` (about 41 min). Record: `docs/helmholtz/tasks/CHA.18.md`.
- [ ] **CHA.19 The CubeCL CPU runtime removed.** Added at CH7.5f (the user, 2026-12-12: "The goal of the cleanup task
  should be to completely remove the CubeCL CPU code paths"). The CPU runtime computes nothing a user needs (the host path
  has its own SIMD kernels) and serves only to run the device code without a GPU; CH7.5f found it the one backend CubeCL
  0.11.4 changed (fma split by LLVM's AArch64 vectorizer, a 100× compile of one `Cpu`-layout kernel). *Done when:* the
  feature `cpu` (of `tetraleaf-kernels`, `-exec`, `-validate`, `-bench` and the spikes), `BackendKind::Cpu` and
  `Backend::Cpu`, every `Cpu` layout (P2P's vector kernels, the leaf operators', the GEMM's, rotation's, the plane waves')
  with its tests, CH7.5f's `fma_may_split` bounds and the CPU-runtime modes of the harnesses removed, and the
  `tracel-llvm` bundle out of the build; the device tests and gates run on CUDA (locust, dps31 by CHA.17) and Metal (the
  M6), each with the coverage they had on the CPU runtime named before and after; CI's `run-tests-kernels` keeps its
  type-checks (`cuda`, `metal` where the runner builds it) and states what runs no device code any more, and the PR asks
  the user to sign off that loss; constraint 1: Laplace's device outputs on CUDA and Metal bit for bit, D9 on locust;
  root `CLAUDE.md`, the crates' `CLAUDE.md` and CONVENTIONS §3.13's CPU-runtime column updated (the last a proposal for
  sign-off). Also (review 2026-12-14, T13): the per-PR device check that replaces the CPU runtime's (for example dps31 through `tools/dps31/remote.sh`, its result in `/verify`) decided before the runtime goes. *Needs:* CHA.17, H7.G (the H7 lane tests on the CPU runtime until then). *Machines:* locust, dps31, the M6
  (Metal). *Sign-off:* CI without device execution; the CONVENTIONS text.
- [x] **CHA.20 Kathleen's strict check at opt-level 1.** Added at the HR, H0 and H8 gate (review 2026-12-14, G5; the user:
  "Accept all (Recommended)"). `check.sbatch`'s two test steps build at CI's opt-level 1 in `target/opt1` by default, the
  log naming the profile; `root strict` passed in 38.5 min (job 692652). Shared with the MPI jobs one job after the other
  (692668). Record `docs/helmholtz/tasks/CHA.20.md`.
