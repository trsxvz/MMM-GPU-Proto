#!/usr/bin/env python3
"""Values of scalars of an input file of Manta (`input_data.xml`).

usage: set-input.py <input> <output> <name>=<value>...

Each line `<scalar name="<name>" type="..." value="..."/>` of the input
takes the given value; a name which is not in the file is an error. The
other lines are copied.
"""
import re
import sys


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    source, output = sys.argv[1:3]
    values = dict(argument.split("=", 1) for argument in sys.argv[3:])
    found = set()
    lines = []
    with open(source) as f:
        for line in f:
            match = re.match(r'\s*<scalar\s+name="([^"]*)"', line)
            if match and match.group(1) in values:
                name = match.group(1)
                line, count = re.subn(r'value="[^"]*"',
                                      f'value="{values[name]}"', line)
                if count != 1:
                    sys.exit(f"{source}: no value in the line of {name}")
                found.add(name)
            lines.append(line)
    missing = sorted(set(values) - found)
    if missing:
        sys.exit(f"{source}: no scalar named {', '.join(missing)}")
    with open(output, "w") as f:
        f.writelines(lines)


if __name__ == "__main__":
    main()
