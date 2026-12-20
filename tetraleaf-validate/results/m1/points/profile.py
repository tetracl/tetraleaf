"""Add observation points to a disposable source copy only."""

from pathlib import Path


def profile(path, pairs, cpu=False):
    file = Path(path)
    source = file.read_text()
    for start, end, name in pairs:
        i = source.index(start)
        j = source.index(end, i)
        timer = f"let start_{name} = std::time::Instant::now();\n"
        elapsed = f"start_{name}.elapsed().as_secs_f64()"
        report = f'eprintln!("part {name} {{}}", {elapsed});\n'
        if cpu:
            timer += """
            let cpu = || std::fs::read_to_string("/proc/thread-self/schedstat").unwrap()
                .split_whitespace().next().unwrap().parse::<u64>().unwrap();
            let initial = cpu();
            """
            report = f'eprintln!("part {name} {{}} {{}}", {elapsed}, cpu() - initial);\n'
        source = source[:i] + timer + source[i:j] + report + source[j:]
    file.write_text(source)


pipeline = "tetraleaf-exec/src/pipeline.rs"
builder = "tetraleaf-exec/src/helmholtz/fmm/build.rs"
device = "fn pooled_keys(" in Path(builder).read_text()
pooled = "fn pooled_keys(" in Path(pipeline).read_text()
if device:
    profile(builder, [
        ("let keys = pooled_keys", "let octree = Octree::new", "keys"),
        ("let octree = Octree::new", "return (keys, Tree", "tree"),
    ], True)
profile(pipeline, [
    ("let keys = match pool" if pooled else "let keys = points_to_morton", "let octree = Octree::new", "keys"),
    ("let owned_sources = ", "let source_leaves = LeafRanges", "gather"),
    ("let octree = Octree::new", "(keys, octree)", "tree"),
], pooled or device)
profile("tetraleaf-plan/src/redistribute.rs", [
    ("let mut local = Ok(())", "let routes = SparseRoutes", "sender"),
    ("let routes = SparseRoutes", "let arrival_leaves:", "exchange"),
    ("let arrival_leaves:", "drop(arrived);", "lookup"),
    ("let receiver = Receiver::new", "Ok(Self {", "receiver"),
], pooled or device)
profile("tetraleaf-plan/src/plan.rs", [
    ("let mut joined = PartialLevel::new", "partial.push(joined);", "join"),
    ("let levels = partial", "let local_windows =", "finish"),
], pooled or device)
