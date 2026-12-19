//! The recording operator (`Recorder`): the call order, the groupings of every batch, every oracle
//! pair issued once and the host-data events, blocking and overlapped (`check_batches`).

use super::*;

/// One level call: (method, level, pass of an M2M), or one host-data event: (event,
/// level of a `SendReduction`, `ReceivedReduction` or `ReceivedMultipoles`, else 0,
/// `None`).
type Call = (&'static str, usize, Option<UpwardPass>);

/// The index lists of one host-data event as the recorder saw them: (event, level, the
/// lists). `SendSources`: the leaves; `ReceivedSources`: the ghost leaves;
/// `SendReduction`, `ReceivedReduction`: the sent and the received boxes of the level;
/// `SendMultipoles`: the sent keys of the replicated top, then the sent boxes of every
/// level; `ReceivedTop`: the received keys of the top; `ReceivedMultipoles`: the received
/// boxes.
type EventLists = (&'static str, usize, Vec<Vec<usize>>);

/// A test operator that computes nothing. It checks every batch it receives (the
/// groupings of design §4.4, both views, buffer shapes) and records every call and every
/// pair, by key, and every host-data event with its index lists
/// (`docs/design/distributed-fmm.md` §6).
pub struct Recorder<'p> {
    pub plan: &'p Plan,
    pub calls: Vec<Call>,
    /// (method, target key, source key) of every pair issued.
    pub pairs: Vec<(&'static str, u64, u64)>,
    /// The index lists of every host-data event, in order.
    pub events: Vec<EventLists>,
    /// The events whose stores or buffers had the wrong shape, or whose packed values or
    /// sent blocks were not as documented.
    pub shape_errors: Vec<&'static str>,
}

impl Recorder<'_> {
    fn key(&self, level: usize, i: u32) -> u64 {
        self.plan.index().key(level, i as usize)
    }

    fn leaf(&self, j: u32) -> u64 {
        self.plan.index().leaf_key(j as usize)
    }

    /// Check both views of a grouped batch and return its (target, source, group)
    /// triples.
    fn grouped<G: Copy + Into<usize>>(&self, view: &GroupedCsr<G>) -> Vec<(u32, u32, usize)> {
        let rows = grouped_rows(view);
        assert_eq!(
            rows,
            grouped_batches(view),
            "both views hold the same pairs"
        );
        rows
    }
}

impl FmmSizes for Recorder<'_> {
    type Value = u32;

    fn multipole_size(&self, _level: usize) -> usize {
        1
    }

    fn local_size(&self, _level: usize) -> usize {
        1
    }

    fn source_point_size(&self) -> usize {
        1
    }

    fn target_input_point_size(&self) -> usize {
        0
    }

    fn target_output_point_size(&self) -> usize {
        1
    }
}

impl FmmOperator for Recorder<'_> {
    fn p2m(&mut self, b: P2m<'_, u32>) {
        assert_eq!(b.multipoles.len(), b.index.len(b.level));
        assert_eq!(b.leaves.nrows(), b.index.len(b.level));
        for t in 0..b.leaves.nrows() {
            for &j in b.leaves.row(t) {
                let pair = ("p2m", self.key(b.level, t as u32), self.leaf(j));
                self.pairs.push(pair);
            }
        }
        self.calls.push(("p2m", b.level, None));
    }

    fn m2m(&mut self, b: M2m<'_, u32>) {
        assert_eq!(b.multipoles.len(), b.index.len(b.level));
        assert_eq!(b.child_multipoles.len(), b.index.len(b.level + 1));
        let triples = self.grouped(b.children);
        // Octant batches: batch o holds every parent whose row has a child of octant o
        // (every parent with a row in all eight, but under the empty-box rule).
        for o in 0..8u8 {
            let parents: Vec<u32> = (0..b.children.nrows() as u32)
                .filter(|&t| b.children.row(t as usize).1.contains(&o))
                .collect();
            assert_eq!(b.children.batch(o as usize).0, parents, "octant batch {o}");
        }
        let method = match b.pass {
            UpwardPass::Local => "m2m local",
            UpwardPass::Global => "m2m global",
        };
        for (t, c, o) in triples {
            let (parent, child) = (self.key(b.level, t), self.key(b.level + 1, c));
            assert_eq!(morton::children(parent).unwrap()[o], child);
            self.pairs.push((method, parent, child));
        }
        self.calls.push(("m2m", b.level, Some(b.pass)));
    }

    fn m2l(&mut self, b: M2l<'_, u32>) {
        // The locals of the level's window (Helmholtz CH8.1d) hold every target.
        assert!(b.locals.boxes().end <= b.index.len(b.level));
        assert_eq!(b.multipoles.len(), b.index.len(b.level));
        for (t, s, d) in self.grouped(b.pairs) {
            assert!(
                b.locals.boxes().contains(&(t as usize)),
                "M2L target in the window"
            );
            let (target, source) = (self.key(b.level, t), self.key(b.level, s));
            let (_, ti) = morton::decode(target);
            let (_, si) = morton::decode(source);
            let offset = [0, 1, 2].map(|k| ti[k] as i64 - si[k] as i64);
            assert_eq!(offset_index(offset), Some(d), "offset index of a V pair");
            self.pairs.push(("m2l", target, source));
        }
        self.calls.push(("m2l", b.level, None));
    }

    fn p2l(&mut self, b: P2l<'_, u32>) {
        assert!(b.locals.boxes().end <= b.index.len(b.level));
        for t in 0..b.x.nrows() {
            for &j in b.x.row(t) {
                assert!(b.locals.boxes().contains(&t), "P2L target in the window");
                let pair = ("p2l", self.key(b.level, t as u32), self.leaf(j));
                self.pairs.push(pair);
            }
        }
        self.calls.push(("p2l", b.level, None));
    }

    fn l2l(&mut self, b: L2l<'_, u32>) {
        assert!(b.locals.boxes().end <= b.index.len(b.level));
        assert!(b.parent_locals.boxes().end <= b.index.len(b.level - 1));
        let triples = self.grouped(b.parents);
        for t in 0..b.parents.nrows() {
            assert!(b.parents.row(t).0.len() <= 1, "one parent per child");
        }
        for (t, p, o) in triples {
            assert!(
                b.locals.boxes().contains(&(t as usize)),
                "L2L child in the window"
            );
            assert!(
                b.parent_locals.boxes().contains(&(p as usize)),
                "L2L parent in the parent level's window"
            );
            let (child, parent) = (self.key(b.level, t), self.key(b.level - 1, p));
            assert_eq!(morton::parent(child), Some(parent));
            assert_eq!(morton::child_index(child), o);
            self.pairs.push(("l2l", child, parent));
        }
        self.calls.push(("l2l", b.level, None));
    }

    fn l2p(&mut self, b: L2p<'_, u32>) {
        assert_eq!(b.leaves, b.index.leaves().local(b.level));
        assert_eq!(b.target_output.nleaves(), b.leaves.len());
        assert_eq!(b.boxes.nrows(), b.leaves.len());
        for r in 0..b.boxes.nrows() {
            for &i in b.boxes.row(r) {
                assert!(
                    b.locals.boxes().contains(&(i as usize)),
                    "L2P box in the window"
                );
                let pair = (
                    "l2p",
                    self.leaf((b.leaves.start + r) as u32),
                    self.key(b.level, i),
                );
                self.pairs.push(pair);
            }
        }
        self.calls.push(("l2p", b.level, None));
    }

    fn m2p(&mut self, b: M2p<'_, u32>) {
        assert_eq!(b.target_output.nleaves(), b.leaves.len());
        assert_eq!(b.w.nrows(), b.leaves.len());
        for r in 0..b.w.nrows() {
            for &s in b.w.row(r) {
                let target = self.leaf((b.leaves.start + r) as u32);
                self.pairs.push(("m2p", target, self.key(b.level + 1, s)));
            }
        }
        self.calls.push(("m2p", b.level, None));
    }

    fn p2p(&mut self, b: P2p<'_, u32>) {
        assert_eq!(b.target_output.nleaves(), b.leaves.len());
        assert_eq!(b.near.nrows(), b.leaves.len());
        assert_eq!(b.sources.nleaves(), b.index.leaves().len());
        for r in 0..b.near.nrows() {
            for &j in b.near.row(r) {
                let target = self.leaf((b.leaves.start + r) as u32);
                self.pairs.push(("p2p", target, self.leaf(j)));
            }
        }
        self.calls.push(("p2p", b.level, None));
    }

    fn host_data(&mut self, event: HostData<'_, u32>) {
        let nleaves = self.plan.index().leaves().len();
        let index = self.plan.index();
        let (name, level, lists, shaped) = match event {
            HostData::Reset => ("reset", 0, Vec::new(), true),
            HostData::SendSources { leaves, sources } => (
                "send sources",
                0,
                vec![leaves.iter().map(|&j| j as usize).collect()],
                sources.nleaves() == nleaves,
            ),
            HostData::ReceivedSources { leaves, sources } => (
                "received sources",
                0,
                vec![leaves.collect()],
                sources.nleaves() == nleaves,
            ),
            HostData::SendReduction {
                level,
                exchange,
                multipoles,
            } => {
                // The sent boxes are final and this rank's: local, or `Global` and owned.
                let boxes = exchange.send_boxes(level);
                let shaped = multipoles.nlevels() == index.nlevels()
                    && boxes.iter().all(|&i| self.plan.computes(level, i as usize));
                (
                    "send reduction",
                    level,
                    vec![boxes.iter().map(|&i| i as usize).collect()],
                    shaped,
                )
            }
            HostData::ReceivedReduction {
                level,
                exchange,
                multipoles,
            } => {
                let boxes = exchange.receive_boxes(level);
                let size = exchange.size(level);
                let buffer = exchange.receive_buffer(level);
                let shaped = buffer.len() == boxes.len() * size
                    && boxes
                        .iter()
                        .zip(buffer.chunks_exact(size))
                        .all(|(&i, chunk)| multipoles.chunk(level, i as usize) == chunk);
                (
                    "received reduction",
                    level,
                    vec![boxes.iter().map(|&i| i as usize).collect()],
                    shaped,
                )
            }
            HostData::SendMultipoles {
                top,
                exchange,
                multipoles,
            } => {
                let mut lists = vec![top.sent_keys().collect::<Vec<_>>()];
                lists.extend(
                    (0..exchange.nlevels())
                        .map(|l| exchange.send_boxes(l).iter().map(|&i| i as usize).collect()),
                );
                // The sent keys of the top are this rank's boxes, final after the
                // reduction: local, or `Global` and owned.
                let shaped = multipoles.nlevels() == index.nlevels()
                    && (0..index.nlevels()).all(|l| multipoles.len(l) == index.len(l))
                    && top.sent_keys().all(|r| {
                        top.slot(r)
                            .is_some_and(|(l, i)| self.plan.computes(l, i as usize))
                    });
                ("send multipoles", 0, lists, shaped)
            }
            HostData::ReceivedTop { top, multipoles } => {
                // The packed values are the slots' values.
                let shaped = top.received_keys().iter().all(|&r| {
                    top.slot(r)
                        .is_some_and(|(l, i)| top.chunk(r) == multipoles.chunk(l, i as usize))
                });
                (
                    "received top",
                    0,
                    vec![top.received_keys().to_vec()],
                    shaped,
                )
            }
            HostData::ReceivedMultipoles {
                level,
                exchange,
                multipoles,
            } => {
                let boxes = exchange.receive_boxes(level);
                let size = exchange.size(level);
                let buffer = exchange.receive_buffer(level);
                let shaped = buffer.len() == boxes.len() * size
                    && boxes
                        .iter()
                        .zip(buffer.chunks_exact(size))
                        .all(|(&i, chunk)| multipoles.chunk(level, i as usize) == chunk);
                (
                    "received multipoles",
                    level,
                    vec![boxes.iter().map(|&i| i as usize).collect()],
                    shaped,
                )
            }
            // The assigned `Global` locals (Helmholtz CH8.6a): the sent boxes are this rank's
            // to form, the received ones another rank's, and the packed values the slots'.
            HostData::SendGlobalLocals {
                level,
                exchange,
                locals,
            } => {
                let boxes = exchange.send_boxes(level);
                let shaped = locals.nlevels() == index.nlevels()
                    && boxes.iter().all(|&i| {
                        self.plan.global_assignee(level, i as usize) == Some(self.plan.rank())
                    });
                (
                    "send global locals",
                    level,
                    vec![boxes.iter().map(|&i| i as usize).collect()],
                    shaped,
                )
            }
            HostData::ReceivedGlobalLocals {
                level,
                exchange,
                locals,
            } => {
                let boxes = exchange.receive_boxes(level);
                let size = exchange.size(level);
                let buffer = exchange.receive_buffer(level);
                let shaped = buffer.len() == boxes.len() * size
                    && boxes
                        .iter()
                        .zip(buffer.chunks_exact(size))
                        .all(|(&i, chunk)| {
                            self.plan
                                .global_assignee(level, i as usize)
                                .is_some_and(|a| a != self.plan.rank())
                                && locals.chunk(level, i as usize) == chunk
                        });
                (
                    "received global locals",
                    level,
                    vec![boxes.iter().map(|&i| i as usize).collect()],
                    shaped,
                )
            }
        };
        if !shaped {
            self.shape_errors.push(name);
        }
        self.calls.push((name, level, None));
        self.events.push((name, level, lists));
    }
}

/// [`expected_calls`] or [`expected_overlapped_calls`].
type ExpectedCalls = fn(usize, Range<usize>) -> Vec<Call>;

/// The global M2M calls of one evaluation from level L − 1 down, each after the events
/// of the reduction of the level below it if that is a reduction level (Phase 5S T5).
fn global_pass(deepest: usize, reduction: &Range<usize>) -> Vec<Call> {
    let mut calls = Vec::new();
    for level in (0..deepest).rev() {
        if reduction.contains(&(level + 1)) {
            calls.extend([
                ("send reduction", level + 1, None),
                ("received reduction", level + 1, None),
            ]);
        }
        calls.push(("m2m", level, Some(UpwardPass::Global)));
    }
    calls
}

/// The level calls and host-data events of one evaluation, in the order of design §7.2
/// and of `docs/design/distributed-fmm.md` §6.2, with the reduction levels `reduction`.
pub fn expected_calls(nlevels: usize, reduction: Range<usize>) -> Vec<Call> {
    let deepest = nlevels - 1;
    let mut calls = vec![
        ("reset", 0, None),
        ("send sources", 0, None),
        ("received sources", 0, None),
    ];
    for level in (0..=deepest).rev() {
        calls.push(("p2m", level, None));
        if level > 0 {
            calls.push(("m2m", level - 1, Some(UpwardPass::Local)));
        }
    }
    calls.extend(global_pass(deepest, &reduction));
    calls.extend([("send multipoles", 0, None), ("received top", 0, None)]);
    for level in 0..=deepest {
        calls.push(("received multipoles", level, None));
    }
    for level in 1..=deepest {
        calls.extend([
            ("l2l", level, None),
            ("m2l", level, None),
            ("p2l", level, None),
        ]);
    }
    for level in 0..=deepest {
        calls.extend([
            ("l2p", level, None),
            ("m2p", level, None),
            ("p2p", level, None),
        ]);
    }
    calls
}

/// The level calls and host-data events of one overlapped evaluation
/// (`Evaluator::evaluate_overlapped`, `docs/design/distributed-fmm.md` §6.5, §8.1): the
/// calls of [`expected_calls`] in the same order, `ReceivedSources` after the local upward
/// pass, and each `ReceivedMultipoles` of level l just before the downward calls of l.
fn expected_overlapped_calls(nlevels: usize, reduction: Range<usize>) -> Vec<Call> {
    let deepest = nlevels - 1;
    let mut calls = vec![("reset", 0, None), ("send sources", 0, None)];
    for level in (0..=deepest).rev() {
        calls.push(("p2m", level, None));
        if level > 0 {
            calls.push(("m2m", level - 1, Some(UpwardPass::Local)));
        }
    }
    calls.push(("received sources", 0, None));
    calls.extend(global_pass(deepest, &reduction));
    calls.extend([("send multipoles", 0, None), ("received top", 0, None)]);
    calls.push(("received multipoles", 0, None));
    for level in 1..=deepest {
        calls.extend([
            ("received multipoles", level, None),
            ("l2l", level, None),
            ("m2l", level, None),
            ("p2l", level, None),
        ]);
    }
    for level in 0..=deepest {
        calls.extend([
            ("l2p", level, None),
            ("m2p", level, None),
            ("p2p", level, None),
        ]);
    }
    calls
}

/// The pairs (method, target, source) of `target` with every one of `sources`.
fn pairs_of(method: &'static str, target: u64, sources: &[u64]) -> Vec<(&'static str, u64, u64)> {
    sources
        .iter()
        .map(|&source| (method, target, source))
        .collect()
}

/// The index lists of the host-data events of one evaluation with the exchanges
/// `sources`, `reduction`, `top` and `multipoles`, in order (see [`EventLists`]).
fn event_lists<T: Equivalence + Copy + Default>(
    nlevels: usize,
    sources: &SourceExchange<T>,
    reduction: &ReductionExchange<T>,
    top: &TopExchange<T>,
    multipoles: &MultipoleExchange<T>,
) -> Vec<EventLists> {
    let as_usize = |values: &[u32]| values.iter().map(|&v| v as usize).collect::<Vec<_>>();
    let mut events = vec![
        ("reset", 0, Vec::new()),
        ("send sources", 0, vec![as_usize(sources.send_leaves())]),
        (
            "received sources",
            0,
            vec![sources.ghost_leaves().collect()],
        ),
    ];
    for level in (1..nlevels).rev() {
        if reduction.levels().contains(&level) {
            events.push((
                "send reduction",
                level,
                vec![as_usize(reduction.send_boxes(level))],
            ));
            events.push((
                "received reduction",
                level,
                vec![as_usize(reduction.receive_boxes(level))],
            ));
        }
    }
    let mut sends = vec![top.sent_keys().collect::<Vec<usize>>()];
    sends.extend((0..nlevels).map(|l| as_usize(multipoles.send_boxes(l))));
    events.push(("send multipoles", 0, sends));
    events.push(("received top", 0, vec![top.received_keys().to_vec()]));
    events.extend((0..nlevels).map(|l| {
        (
            "received multipoles",
            l,
            vec![as_usize(multipoles.receive_boxes(l))],
        )
    }));
    events
}

/// The index lists the host-data events of one evaluation must carry, in order (see
/// [`EventLists`]), from exchanges built independently of the evaluator's, with the
/// recorder's sizes and `counts`. Collective.
pub fn expected_events<C: CommunicatorCollectives>(
    name: &str,
    comm: &C,
    plan: &Plan,
    counts: &[usize],
    options: ExchangeOptions,
) -> Vec<EventLists> {
    let ExchangeOptions {
        routing,
        node,
        top_cap,
        multipole_buffers,
        zero_levels,
    } = options;
    let nlevels = plan.nlevels();
    let sizes = vec![1; nlevels];
    let sources = SourceExchange::<u32>::new(plan, comm, counts, 1)
        .unwrap_or_else(|error| panic!("{name}: source exchange: {error}"));
    let reduction = ReductionExchange::<u32>::with_zero_levels(plan, comm, &sizes, zero_levels)
        .unwrap_or_else(|error| panic!("{name}: reduction: {error}"));
    let top = TopExchange::<u32>::with_cap(plan, comm, &sizes, &reduction, top_cap)
        .unwrap_or_else(|error| panic!("{name}: replicated top: {error}"));
    let multipoles = MultipoleExchange::<u32>::new(
        plan,
        comm,
        &sizes,
        &reduction,
        &top,
        routing,
        node,
        multipole_buffers,
    )
    .unwrap_or_else(|error| panic!("{name}: multipole exchange: {error}"));
    event_lists(nlevels, &sources, &reduction, &top, &multipoles)
}

/// Check the recorded host-data events of `recorder` against `expected`, and the kinds of
/// what they name: every box sent is one this rank computes (a local leaf or interior
/// box, or a `Global` box it owns), every slot written one another rank computes.
/// Returns the defects found, so that the verdict can be agreed on every rank.
fn event_defects(recorder: &Recorder<'_>, expected: &[EventLists]) -> Vec<String> {
    let index = recorder.plan.index();
    let mut defects: Vec<String> = recorder
        .shape_errors
        .iter()
        .map(|event| format!("{event}: a store, a buffer or a sent block"))
        .collect();
    if recorder.events.len() != expected.len() {
        defects.push(format!(
            "{} events, expected {}",
            recorder.events.len(),
            expected.len()
        ));
    }
    for (got, want) in recorder.events.iter().zip(expected) {
        if got != want {
            defects.push(format!("{} (level {}): index lists differ", want.0, want.1));
        }
    }
    let plan = recorder.plan;
    for (event, level, lists) in &recorder.events {
        match *event {
            "send sources" if lists[0].iter().any(|&j| j >= index.leaves().nlocal()) => {
                defects.push("send sources: a leaf that is not local".into());
            }
            "send multipoles" => {
                for (l, boxes) in lists[1..].iter().enumerate() {
                    if boxes.iter().any(|&i| !plan.computes(l, i)) {
                        defects.push(format!("send multipoles: a box on level {l} not ours"));
                    }
                }
            }
            "send reduction" if lists[0].iter().any(|&i| !plan.computes(*level, i)) => {
                defects.push(format!("send reduction: a box on level {level} not ours"));
            }
            "received reduction" | "received multipoles"
                if lists[0].iter().any(|&i| plan.computes(*level, i)) =>
            {
                defects.push(format!("{event}: a box on level {level} of ours"));
            }
            _ => {}
        }
    }
    defects
}

/// Evaluate with a recording operator: every level gets every call once, in pass order;
/// every batch honours its grouping; and the pairs issued are exactly the pairs of the
/// oracle lists, each once, the global M2M pairs on the owner of the parent only. The host-data events (`docs/design/distributed-fmm.md` §6)
/// come in their place among the level calls, on every rank, with the index lists of the
/// exchanges; their verdict is agreed on every rank. With `overlapped`, through
/// `Evaluator::evaluate_overlapped` (Phase 5 T9): the same calls, groupings, pairs, events
/// and lists, the events in the overlapped places. The multipole exchange routes by
/// `routing` (Phase 5S T8s), with this rank's node.
pub fn check_batches<C: CommunicatorCollectives>(
    name: &str,
    octree: &Octree<'_, C>,
    (oracle, empty): (&OracleLists, Option<&EmptyOracle>),
    plan: &Plan,
    overlapped: bool,
    options: ExchangeOptions,
) {
    let (name, expected_calls): (&str, ExpectedCalls) = if overlapped {
        (&format!("{name}, overlapped"), expected_overlapped_calls)
    } else {
        (name, expected_calls)
    };
    let nlocal = plan.index().leaves().nlocal();
    let counts: Vec<usize> = (0..nlocal)
        .map(|j| hashed_count(plan.index().leaf_key(j)))
        .collect();
    let comm = octree.comm();
    let expected_events = expected_events(name, comm, plan, &counts, options);
    let recorder = Recorder {
        plan,
        calls: Vec::new(),
        pairs: Vec::new(),
        events: Vec::new(),
        shape_errors: Vec::new(),
    };
    let mut evaluator = Evaluator::with_options(plan, comm, recorder, &counts, &counts, options)
        .unwrap_or_else(|error| panic!("{name}: evaluator: {error}"));
    if overlapped {
        evaluator.evaluate_overlapped();
    } else {
        evaluator.evaluate();
    }
    let recorder = evaluator.operator();
    let calls = expected_calls(plan.nlevels(), plan.reduction_levels());

    // The events, agreed: every rank receives each of them, in order, with its lists.
    let mut defects = event_defects(recorder, &expected_events);
    if recorder.calls != calls {
        defects.push("the order of the calls and events".into());
    }
    // The evaluator's exchanges, read through its accessors (Phase 5 T8), name the lists
    // its events carried.
    let accessed = event_lists(
        plan.nlevels(),
        evaluator.source_exchange(),
        evaluator.reduction_exchange(),
        evaluator.top_exchange(),
        evaluator.multipole_exchange(),
    );
    let sources = evaluator.source_exchange();
    if accessed != recorder.events || sources.leaf_counts()[..nlocal] != counts[..] {
        defects.push("the exchanges' accessors and the events' lists differ".into());
    }
    let mut per_rank = [0usize; 2];
    comm.all_reduce_into(
        &recorder.events.len(),
        &mut per_rank[0],
        SystemOperation::min(),
    );
    comm.all_reduce_into(
        &recorder.events.len(),
        &mut per_rank[1],
        SystemOperation::max(),
    );
    let events = 5 + plan.nlevels() + 2 * plan.reduction_levels().len();
    if per_rank != [events; 2] {
        defects.push(format!(
            "events per rank between {} and {}, expected {events}",
            per_rank[0], per_rank[1]
        ));
    }
    let mut failed = 0usize;
    comm.all_reduce_into(&defects.len(), &mut failed, SystemOperation::sum());
    assert!(
        failed == 0,
        "rank {}: {name}: {failed} host-data defects on all ranks, here: {defects:?}",
        comm.rank()
    );
    assert_eq!(recorder.calls, calls, "{name}");

    let held = held_keys(plan);
    let mut expected = Vec::new();
    for (&key, &kind) in &held {
        if kind.is_ghost() {
            continue;
        }
        let entries = |method, sources: &[u64]| pairs_of(method, key, sources);
        let [u, v, w, x] = &oracle[&key];
        expected.extend(entries("m2l", v));
        expected.extend(entries("p2l", x));
        if let Some(parent) = morton::parent(key)
            && needs_local(&held, octree.coarse_tree_leafs(), key)
            && has_targets(empty, key)
        {
            expected.push(("l2l", key, parent));
        }
        let children = match kind {
            KeyType::LocalInterior | KeyType::Global => kept_children(empty, key).0,
            _ => Vec::new(),
        };
        match kind {
            KeyType::LocalLeaf => {
                expected.extend([("p2m", key, key), ("l2p", key, key), ("p2p", key, key)]);
                expected.extend(entries("m2p", w));
                expected.extend(entries("p2p", u));
            }
            KeyType::LocalInterior => expected.extend(entries("m2m local", &children)),
            // Only the owner forms a `Global` box (Phase 5S T5).
            KeyType::Global if computes(octree, &held, key) => {
                expected.extend(entries("m2m global", &children))
            }
            KeyType::Global => {}
            _ => unreachable!(),
        }
    }
    expected.sort_unstable();
    let mut issued = recorder.pairs.clone();
    issued.sort_unstable();
    assert_eq!(
        issued.len(),
        expected.len(),
        "{name}: number of pairs issued"
    );
    assert!(
        issued == expected,
        "{name}: every list pair is issued exactly once"
    );
}
