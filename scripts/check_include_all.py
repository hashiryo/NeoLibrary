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
5 通り目は、`using namespace std;` と、u64 や ll のような別名を利用者が先に書いた形。関数の中で `using namespace X_internal;` と
したヘッダが内部の u64 を使うと、利用者の u64 とあいまいになって組めない (2026-12-27 に RollingHash2D.hpp で見つけた)。
6、7 通り目は、G、V、MOD のようなグローバル変数や、Node、Big のような型を利用者が先に宣言した形。
関数の中で `using namespace` をしたヘッダが内部の同じ名前を使うと、利用者の名前とあいまいになって組めない (2026-12-29 に two_squares、NTT の核、chromatic_number などで見つけた)。
ライブラリが公開している名前 (dist、Edge、Tree、Point など) は、ぶつかって当然なので入れない。
8 通り目は C++20 で組む形。ARCHITECTURE.md の決まりは、ヘッダを C++20 で組めるように書くこと (2026-12-29 に std::unreachable が混ざっていた)。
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
import string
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
# 利用者がよく書く別名。型は、内部の別名と同じにならないように、関係のない型にする (同じ型の別名どうしは、あいまいにならない)。
ALIASES = "ll ull ld i8 u8 i16 u16 i32 u32 i64 u64 i128 u128 pii pll vi vll vvi".split()
STD = "algorithm array bit bitset chrono cmath complex cstdint cstdio cstring deque functional iostream limits map numeric optional queue random set span string tuple unordered_map utility vector"
USER = "".join(f"#include <{h}>\n" for h in STD.split()) + "using namespace std;\nstruct user_type_ {};\n" + "".join(
    f"using {a}= user_type_;\n" for a in ALIASES)
PUBLIC = set("Arc CSR Circle Dir Edge Line Matrix Point Polygon Segment Tree Trie dist gcd lcm".split())
VARS = [x for x in [*string.ascii_uppercase, *string.ascii_lowercase, *"MOD mod INF inf EPS MAX MIN LOG SZ NN MAXN ans res cnt sum num vec vis par graph edges adj deg idx pos len val key node root seq ord head tail nxt prv col row dx dy dp memo fact inv pw que st stk mp vs es ps xs ys".split()] if x not in PUBLIC]
TYPES = [x for x in "Node Graph Mat Matrix State Item Data Query Pair Trie Heap Info Tag Big Op Val Ret Res Cell Seg Frame Entry Ball Box Term S F E T V M U P Q R W X Y Z A B C D G H I J K N O".split() if x not in PUBLIC]
FUNCS = "solve dfs bfs init add sub mul merge unite get set query update build calc check count push pop rec read print out power comb chmin chmax".split()
ERROR = re.compile(r"^(.*?):(\d+):(?:\d+:)? (?:fatal )?error: (.*)$", re.M)


def combinable(includes: dict[str, set[str]]) -> list[str]:
    """一緒に include できるヘッダ。EXCLUSIVE と、KEEP を通らずに EXCLUSIVE を読むヘッダを除く。"""
    dropped = set(EXCLUSIVE)
    while True:
        more = {h for h, inc in includes.items() if h != KEEP and h not in dropped and inc & dropped}
        if not more:
            return sorted(h for h in includes if h not in dropped)
        dropped |= more


def sources(headers: list[str]) -> dict[str, str]:
    def text(order: list[str]) -> str:
        return "".join(f'#include "{h}"\n' for h in order) + "int main() {}\n"

    result = {"パスの順": text(headers), "逆順": text(headers[::-1])}
    for seed in (1, 2):
        shuffled = headers[:]
        random.Random(seed).shuffle(shuffled)
        result[f"乱数の順 {seed}"] = text(shuffled)
    result["利用者の別名のあと"] = USER + text(headers)
    std = "".join(f"#include <{h}>\n" for h in STD.split()) + "using namespace std;\n"
    result["利用者の変数と関数のあと"] = std + "".join(f"int {x};\n" for x in VARS) + "".join(f"void {x}() {{}}\n" for x in FUNCS) + text(headers)
    result["利用者の型のあと"] = std + "".join(f"struct {x} {{}};\n" for x in TYPES) + text(headers)
    result["C++20"] = text(headers)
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

    def compile_one(item: tuple[str, str]) -> tuple[str, int, str]:
        name, source = item
        with tempfile.NamedTemporaryFile("w", suffix=".cpp") as f:
            f.write(source)
            f.flush()
            std = ["-std=gnu++20"] if name == "C++20" else []  # 後に書いた -std が勝つ。ヘッダは C++20 で組めるように書く
            cmd = [args.cxx, *flags, *std, "-w", "-fsyntax-only", f.name]
            proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
        return name, proc.returncode, proc.stderr

    failed = False
    with ThreadPoolExecutor(4) as pool:
        for name, code, log in pool.map(compile_one, sources(headers).items()):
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
