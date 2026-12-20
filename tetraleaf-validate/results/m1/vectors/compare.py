"""In a compute job, join the four contiguous rank shares and compare against main."""

import hashlib
import sys
from pathlib import Path

cases = [("w1-500", 1989437), ("w3-100", 4031442)]
cores, baseline, candidate = sys.argv[1:4]
out = Path(candidate)
if len(sys.argv) == 4:
    with (out / "A11").open("x") as summary:
        for case, n in cases:
            for eps in ("1e-6", "1e-8"):
                for v in range(8):
                    key = f"v8-{case}-{eps}-{cores}-{v}"
                    row = [key]
                    for side in ("single", "batch"):
                        name = f"{key}.{side}"
                        digest = hashlib.sha256()
                        with (out / name).open("xb") as f:
                            for rank in range(4):
                                part = f"{name}.{rank}"
                                data = (out / part).read_bytes()
                                if not data or data != (Path(baseline) / part).read_bytes():
                                    raise ValueError(part)
                                digest.update(data)
                                f.write(data)
                            if f.tell() != 64 * n:
                                raise ValueError(name)
                            row.extend([f.tell() // 8, digest.hexdigest()])
                    print(*row, file=summary)

# Explicit pricing controls are independent of the default-choice matrix.
else:
    if len(sys.argv) != 5 or baseline != "--controls":
        raise ValueError("expected CORES MAIN BATCH or CORES --controls BATCH CONTROLS")
    for mode in ("waves", "form"):
        for case, n in cases:
            for eps in ("1e-6", "1e-8"):
                seen = set()
                for v in range(8):
                    digest = hashlib.sha256()
                    size = 0
                    for rank in range(4):
                        name = f"v8-{case}-{eps}-{cores}-{v}.{mode}"
                        a = (out / f"{name}.{rank}").read_bytes()
                        b = (Path(sys.argv[4]) / f"{name}-single.{rank}").read_bytes()
                        if not a or a != b:
                            raise ValueError(name)
                        size += len(a)
                        digest.update(a)
                    if size != 64 * n or digest.digest() in seen:
                        raise ValueError(f"wrong size or repeated vector: {name}")
                    seen.add(digest.digest())
