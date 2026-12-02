#!/usr/bin/env python3
"""State of the GPUs during the GPU computations of a job of measure.slurm
run with FM_GPU_STATE (and FM_TRACE_ALL), to relate the time per step of a
computation to the clocks, the temperatures and the power of the GPUs and
to the time spent in the kernels of each GPU.

usage: gpu-state.py <results directory>

One line per GPU computation, in the order of the job (Markdown):

- time per step (ms) and time after the loop (s);
- from <name>.gpu-samples.txt (FM_GPU_STATE=2, GPUs of the first node
  sampled every 2 s by rocm-smi during the computation), per GPU: the
  smallest and the largest speeds of the clocks sclk, fclk and mclk seen
  while the GPU computes (sclk above 500 MHz: it is about 95 MHz when the
  GPU is idle), with the mean of sclk, the largest junction temperature
  and the mean power;
- from <name>.gpus.txt (state before and after the computation, all the
  nodes): the smallest free memory of a NUMA node before the computation;
- from kernels-<name>.txt (FM_TRACE_ALL=1): the time spent in kernels by
  each GPU (s).
"""
import csv
import os
import re
import sys


def samples(path):
    """card -> lists of the values sampled while the GPU is used"""
    cards = {}
    if not os.path.exists(path):
        return cards
    header = None
    for line in open(path, errors="replace"):
        line = line.strip()
        if line.startswith("device,"):
            header = next(csv.reader([line]))
            continue
        if not line.startswith("card") or header is None:
            continue
        row = dict(zip(header, next(csv.reader([line]))))
        m = re.search(r"(\d+)", row.get("sclk clock speed:", ""))
        if not m or int(m[1]) < 500:
            continue
        c = cards.setdefault(row["device"], {"sclk": [], "fclk": [],
                                             "mclk": [], "temperature": [],
                                             "power": []})
        for key in "sclk", "fclk", "mclk":
            m = re.search(r"(\d+)", row.get(key + " clock speed:", ""))
            if m:
                c[key].append(int(m[1]))
        for k, v in row.items():
            try:
                if "junction" in k:
                    c["temperature"].append(float(v))
                elif "Power" in k:
                    c["power"].append(float(v))
            except ValueError:
                pass
    return cards


def span(values, unit="", mean=False):
    if not values:
        return "-"
    if min(values) == max(values):
        return f"{min(values)}{unit}"
    text = f"{min(values)} to {max(values)}{unit}"
    if mean:
        text += f" (mean {sum(values) / len(values):.0f})"
    return text


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    d = sys.argv[1]
    print("| computation | ms per step | after the loop (s) | sclk of the "
          "GPUs while computing (MHz) | fclk (MHz) | mclk (MHz) | largest "
          "temperature (C) | mean power (W) | smallest free memory of a "
          "NUMA node before (GB) | time in kernels per GPU (s) |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for line in open(os.path.join(d, "series.txt")):
        fields = line.split()
        if len(fields) < 8 or fields[1] != "gpu":
            continue
        name = fields[0]
        values = dict(x.split("=", 1) for x in fields[7:] if "=" in x)
        cards = samples(os.path.join(d, name + ".gpu-samples.txt"))
        order = sorted(cards)
        free = "-"
        state = os.path.join(d, name + ".gpus.txt")
        if os.path.exists(state):
            text = open(state, errors="replace").read().split("== after")[0]
            sizes = [int(x) for x in re.findall(r"free: (\d+) MB", text)]
            if sizes:
                free = f"{min(sizes) / 1024:.0f}"
        busy = "-"
        kernels = os.path.join(d, f"kernels-{name}.txt")
        if os.path.exists(kernels):
            busy = ", ".join(re.findall(r"busy (\S+) s of",
                                        open(kernels).read()))
        print(f"| {name} ({fields[2]}) | {values.get('per_step', '-')} | "
              f"{values.get('after', '-')} | "
              + "; ".join(span(cards[c]["sclk"], mean=True)
                          for c in order) + " | "
              + "; ".join(span(cards[c]["fclk"]) for c in order) + " | "
              + "; ".join(span(cards[c]["mclk"]) for c in order) + " | "
              + "; ".join(f"{max(cards[c]['temperature']):.0f}"
                          if cards[c]["temperature"] else "-"
                          for c in order) + " | "
              + "; ".join(f"{sum(cards[c]['power']) / len(cards[c]['power']):.0f}"
                          if cards[c]["power"] else "-" for c in order)
              + f" | {free} | {busy} |")


if __name__ == "__main__":
    main()
