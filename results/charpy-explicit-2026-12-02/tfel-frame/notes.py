#!/usr/bin/env python3
"""Registers and private memory of the kernels of a code object of an AMD
GPU, from the output of `llvm-readelf --notes` (standard input)."""
import re
import sys

text = sys.stdin.read()
names = list(re.finditer(r"\.name:\s+(\S+)", text))
for k, m in enumerate(names):
    name = m.group(1)
    if name.endswith(".kd"):
        continue
    end = names[k + 1].start() if k + 1 < len(names) else len(text)

    def get(key):
        # the fields of a kernel follow its name (sorted keys of the
        # metadata), except the ones sorted before `.name`
        after = re.search(key + r":\s+(\S+)", text[m.start():end])
        if after:
            return after.group(1)
        before = re.findall(key + r":\s+(\S+)",
                            text[max(0, m.start() - 1500):m.start()])
        return before[-1] if before else "?"

    h = re.search(r"Hypothesis10HypothesisE(\d+)", name)
    print("   kernel (hypothesis %s): private memory %5s B, VGPR %4s, SGPR %4s"
          % (h.group(1) if h else "?",
             get(r"\.private_segment_fixed_size"), get(r"\.vgpr_count"),
             get(r"\.sgpr_count")))
