#!/usr/bin/env python3
"""Build the native proposal tool and the independent Arb verifier."""

import argparse
import os
from pathlib import Path
import shlex
import subprocess


HERE = Path(__file__).resolve().parent


def pkg_config(item):
    return shlex.split(subprocess.check_output(["pkg-config", item, "flint"], text=True))


def build(args):
    cc = shlex.split(os.environ.get("CC", "cc"))
    cxx = shlex.split(os.environ.get("CXX", "c++"))
    common = ["-O3", "-Wall", "-Wextra", "-Werror"]
    if args.sysroot:
        common.extend(("-isysroot", str(args.sysroot)))
    args.output.mkdir()
    propose = args.output / "propose"
    check = args.output / "verify-arb"
    subprocess.run([*cxx, *common, "-std=c++20", "-ffp-contract=off", "-I", args.proof_dir,
                    HERE / "propose.cpp", "-o", propose], check=True)
    includes = [flag for path in args.flint_include for flag in ("-isystem", str(path))]
    if args.flint_source_layout:
        includes.append("-DDYADIC_FLINT_SOURCE_LAYOUT")
    if args.flint_library:
        libraries = [str(args.flint_library)]
        if args.wheel_install_name:
            libraries.extend((f"-Wl,-rpath,{args.flint_library.resolve().parent}", "-Wl,-headerpad_max_install_names"))
    else:
        includes += pkg_config("--cflags")
        libraries = pkg_config("--libs")
    subprocess.run([*cc, *common, "-std=c11", *includes, HERE / "verify-arb.c", *libraries, "-o", check], check=True)
    if args.wheel_install_name:
        tool = Path(cc[0]).resolve().with_name("install_name_tool")
        subprocess.run([tool, "-change", args.wheel_install_name, "@rpath/" + args.flint_library.name, check], check=True)
        subprocess.run(["codesign", "-f", "-s", "-", check], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proof-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--sysroot", type=Path)
    parser.add_argument("--flint-include", type=Path, action="append", default=[])
    parser.add_argument("--flint-source-layout", action="store_true")
    parser.add_argument("--flint-library", type=Path)
    parser.add_argument("--wheel-install-name")
    args = parser.parse_args()
    if args.wheel_install_name and not args.flint_library:
        parser.error("--wheel-install-name requires --flint-library")
    build(args)
