#!/usr/bin/env python3
"""Histories of the Charpy impact test (option --output-period of the case).

usage: history.py <history> [<other history>...] [--samples n]

Prints, for the first history: the first lines where the striker and the
supports act on the specimen, `n` lines equally spaced (default 12: time,
displacement of the striker, deflection, forces of the striker and of the
supports, energies, relative size of the momentum along x and z), the
largest relative difference between the kinetic energy and the one of the
velocities at the middle of the steps, and the time per step over windows
of lines (wall clock of the lines). Each other history is then compared to
the first one: largest difference of each quantity over the common lines,
relative to the largest value of the quantity, when the two histories have
the same steps; otherwise the quantities are interpolated in time at the
times of the first history (meshes or time steps which differ).
"""
import sys

QUANTITIES = ("deflection", "striker_force_y", "supports_force_y",
              "kinetic_energy", "internal_work", "constraints_work",
              "momentum_y")


def load(path):
    columns, rows = [], []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                columns = line[1:].split()
            elif line.strip():
                rows.append([float(x) for x in line.split()])
    return {name: [r[i] for r in rows] for i, name in enumerate(columns)}


def interpolate(t, times, values):
    """linear interpolation of a history at the time t"""
    if t <= times[0]:
        return values[0]
    for i in range(1, len(times)):
        if t <= times[i]:
            w = (t - times[i - 1]) / (times[i] - times[i - 1])
            return (1 - w) * values[i - 1] + w * values[i]
    return values[-1]


def describe(h, samples):
    n = len(h["step"])
    for name in "striker", "supports":
        first = next((i for i in range(n) if h[name + "_nodes"][i] > 0), None)
        if first is None:
            print(f"{name}: no contact")
        else:
            print(f"{name}: first contact at the line of the step "
                  f"{int(h['step'][first])}, t = {h['time'][first]:.4e} s")
    print("\n| t (ms) | striker (mm) | deflection (mm) | striker force (kN) "
          "| nodes | supports force (kN) | nodes | kinetic (J) | internal "
          "work (J) | contact work (J) | Px / Py | Pz / Py |")
    print("|" + "---|" * 12)
    for k in range(1, samples + 1):
        i = min(n - 1, k * n // samples - 1)
        py = h["momentum_y"][i] or 1.0
        print(f"| {1e3 * h['time'][i]:.3f} "
              f"| {-1e3 * h['striker_displacement'][i]:.3f} "
              f"| {-1e3 * h['deflection'][i]:.4f} "
              f"| {-1e-3 * h['striker_force_y'][i]:.2f} "
              f"| {int(h['striker_nodes'][i])} "
              f"| {1e-3 * h['supports_force_y'][i]:.2f} "
              f"| {int(h['supports_nodes'][i])} "
              f"| {h['kinetic_energy'][i]:.4f} | {h['internal_work'][i]:.3f} "
              f"| {h['constraints_work'][i]:.3f} "
              f"| {h['momentum_x'][i] / py:.1e} "
              f"| {h['momentum_z'][i] / py:.1e} |")
    gaps = [abs(k - kh) / k
            for k, kh in zip(h["kinetic_energy"], h["half_step_kinetic_energy"])
            if k > 1e-9]
    if gaps:
        print(f"\nlargest relative difference between the kinetic energy "
              f"and the one of the velocities at the middle of the steps: "
              f"{max(gaps):.2e}")
    balance = [abs(kh + wi - wc)
               for kh, wi, wc in zip(h["half_step_kinetic_energy"],
                                     h["internal_work"],
                                     h["constraints_work"])]
    scale = max(max(abs(x) for x in h[q]) for q in
                ("kinetic_energy", "internal_work", "constraints_work"))
    if scale > 0:
        print(f"largest error of the balance of the energies: "
              f"{max(balance) / scale:.1e} of the largest energy")
    if "wall_time" in h and n > 8:
        w = max(1, n // 8)
        times = []
        for i in range(w, n, w):
            steps = h["step"][i] - h["step"][i - w]
            times.append(1e3 * (h["wall_time"][i] - h["wall_time"][i - w])
                         / steps)
        print("time per step over 8 windows of the history (ms, outputs "
              "included): " + " ".join(f"{x:.4f}" for x in times))


def compare(a, b, name):
    same = a["step"] == b["step"]
    result = []
    for q in QUANTITIES:
        scale = max(abs(x) for x in a[q]) or 1.0
        if same:
            d = max(abs(x - y) for x, y in zip(a[q], b[q]))
        else:
            d = max(abs(x - interpolate(t, b["time"], b[q]))
                    for t, x in zip(a["time"], a[q]) if t <= b["time"][-1])
        result.append(f"{q} {d / scale:.1e}")
    print(f"{name} ({'same steps' if same else 'interpolated in time'}): "
          + ", ".join(result))


def main():
    arguments = sys.argv[1:]
    samples = 12
    if "--samples" in arguments:
        i = arguments.index("--samples")
        samples = int(arguments[i + 1])
        del arguments[i:i + 2]
    if not arguments:
        sys.exit(__doc__)
    reference = load(arguments[0])
    describe(reference, samples)
    if len(arguments) > 1:
        print("\nlargest differences to the first history, relative to the "
              "largest value of each quantity:")
    for path in arguments[1:]:
        compare(reference, load(path), path.split("/")[-1])


if __name__ == "__main__":
    main()
