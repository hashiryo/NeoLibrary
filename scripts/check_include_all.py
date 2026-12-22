#!/usr/bin/env python3
# /// script
# requires-python = ">=3.12"
# ///
"""neo/ のヘッダを全部まとめて include しても組めるかを確かめる。

ヘッダを 1 本ずつ組む検査では、2 本を一緒に include したときの名前のぶつかりが見つからない。
2026-12-22 に初めて全部をまとめて組んだところ、次の 2 組が見つかった。

- sqrt_mod.hpp が `using namespace` のあとに呼ぶ `solve<Ops>(...)` と、linalg/solve.hpp の `solve`
- sigma_sum.hpp の internal の `Dir` と、adjacency.hpp の `Dir`

1 組目のように、読む順によって出たり出なかったりする誤りがあるので、パスの順、その逆順、乱数で並べた順の 4 通りで組む。
構文だけの検査 (-fsyntax-only) なので、1 通りは 10 秒から 30 秒で終わる。
テンプレートの中の、実体化して初めて出る誤りは見つからない。
NTT の核は 1 つの翻訳単位に 1 本と決めてあるので、既定の ntt.hpp だけを残し、ほかの核と、それを読むヘッダは除く。

使い方 (NeoLibrary のルートで):
    python3 scripts/check_include_all.py
    python3 scripts/check_include_all.py --cxx g++-15 --flags "-std=gnu++23 -march=x86-64-v3 -mpclmul -mvpclmulqdq -I."
"""

import argparse
import random
import re
import shlex
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
# 既定の ntt.hpp とは一緒に読めない核。ntt_avx2_impl.hpp と ntt_scalar_impl.hpp は、核のヘッダの中から読む部品。
EXCLUSIVE = {
    "neo/base/core/convolve/ntt_scalar.hpp",
    "neo/base/core/convolve/ntt_simd.hpp",
    "neo/base/core/convolve/ntt_avx2_impl.hpp",
    "neo/base/core/convolve/ntt_scalar_impl.hpp",
}
KEEP = "neo/base/core/convolve/ntt.hpp"
INCLUDE = re.compile(r'^\s*#\s*include\s*"(neo/[^"]+)"', re.M)
ERROR = re.compile(r"^(.*?):(\d+):(?:\d+:)? (?:fatal )?error: (.*)$", re.M)


def combinable(includes: dict[str, set[str]]) -> list[str]:
    """一緒に include できるヘッダ。EXCLUSIVE と、KEEP を通らずに EXCLUSIVE を読むヘッダを除く。"""
    dropped = set(EXCLUSIVE)
    while True:
        more = {h for h, inc in includes.items() if h != KEEP and h not in dropped and inc & dropped}
        if not more:
            return sorted(h for h in includes if h not in dropped)
        dropped |= more


def orders(headers: list[str]) -> dict[str, list[str]]:
    result = {"パスの順": headers, "逆順": headers[::-1]}
    for seed in (1, 2):
        shuffled = headers[:]
        random.Random(seed).shuffle(shuffled)
        result[f"乱数の順 {seed}"] = shuffled
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--cxx", default="c++")
    parser.add_argument("--flags", help="コンパイラのオプション。省くと compile_flags.txt を使う")
    args = parser.parse_args()
    flags = shlex.split(args.flags) if args.flags else (ROOT / "compile_flags.txt").read_text().split()

    paths = [p.relative_to(ROOT).as_posix() for p in (ROOT / "neo").rglob("*.hpp")]
    headers = combinable({p: set(INCLUDE.findall((ROOT / p).read_text())) for p in paths})
    print(f"{len(paths)} 本のうち {len(headers)} 本をまとめて組みます")

    def compile_one(item: tuple[str, list[str]]) -> tuple[str, int, str]:
        name, order = item
        with tempfile.NamedTemporaryFile("w", suffix=".cpp") as f:
            f.write("".join(f'#include "{h}"\n' for h in order) + "int main() {}\n")
            f.flush()
            cmd = [args.cxx, *flags, "-w", "-fsyntax-only", f.name]
            proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
        return name, proc.returncode, proc.stderr

    failed = False
    with ThreadPoolExecutor(4) as pool:
        for name, code, log in pool.map(compile_one, orders(headers).items()):
            print(f"{name}: {'ok' if code == 0 else '組めません'}")
            if code == 0:
                continue
            failed = True
            errors = [f"  {Path(p).as_posix()}:{line}: {text}" for p, line, text in ERROR.findall(log)]
            print("\n".join(errors[:10]) or log[:2000])
            if len(errors) > 10:
                print(f"  ほかに {len(errors) - 10} 件")
    return failed


if __name__ == "__main__":
    sys.exit(main())
