#!/usr/bin/env python3
"""Tests of a build directory kept for a later run on another node (for
instance the tests on a GPU of a build made on a login node, whose build
directory is lost): for each test of ctest selected by a regular
expression, the files of its command which are in the given directory
(executables, libraries, data) are copied in the destination directory,
and a script <destination>/<test>.sh runs the command, in its working
directory if it is kept, with the environment of the test (property
ENVIRONMENT) and the arguments given to the script appended.

usage: keep-tests.py [--also <path>]... <build directory> <regex> <prefix>
                     <destination>

<prefix>: directory whose files are copied (the build and source trees of
the job, which are removed after it). --also: file of the build directory
which the tests read without naming it on their command line (for instance
the default library of the behaviour of a case, src/libBehaviour.so),
copied at the same relative path in the destination, where the tests run.
Prints the names of the tests kept.
"""
import json
import os
import shlex
import shutil
import subprocess
import sys


def main():
    arguments = sys.argv[1:]
    also = []
    while len(arguments) > 1 and arguments[0] == "--also":
        also.append(arguments[1])
        del arguments[:2]
    if len(arguments) != 4:
        sys.exit(__doc__)
    build, regex, prefix, destination = arguments
    prefix = os.path.realpath(prefix)
    os.makedirs(destination, exist_ok=True)
    for path in also:
        target = os.path.join(destination, path)
        os.makedirs(os.path.dirname(target) or destination, exist_ok=True)
        shutil.copy2(os.path.join(build, path), target)
    output = subprocess.run(["ctest", "--show-only=json-v1", "-R", regex],
                            cwd=build, check=True, capture_output=True,
                            text=True).stdout
    for test in json.loads(output).get("tests", []):
        properties = {p["name"]: p["value"]
                      for p in test.get("properties", [])}
        directory = properties.get("WORKING_DIRECTORY", build)
        command = []
        for argument in test["command"]:
            path = os.path.realpath(os.path.join(directory, argument))
            if os.path.isfile(path) and path.startswith(prefix + os.sep):
                target = os.path.join(destination, os.path.basename(path))
                shutil.copy2(path, target)
                command.append(target)
            else:
                command.append(argument)
        environment = properties.get("ENVIRONMENT", [])
        if isinstance(environment, str):
            environment = environment.split(";")
        script = os.path.join(destination, test["name"] + ".sh")
        with open(script, "w") as f:
            f.write("#!/bin/bash\n# test " + test["name"] +
                    " kept by keep-tests.py\n")
            f.write("cd " + shlex.quote(os.path.realpath(destination)) +
                    " || exit 1\n")
            f.write("exec env " + " ".join(shlex.quote(e)
                                           for e in environment) + " " +
                    " ".join(shlex.quote(a) for a in command) + ' "$@"\n')
        os.chmod(script, 0o755)
        print(test["name"])


if __name__ == "__main__":
    main()
