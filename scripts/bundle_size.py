"""提出用に 1 ファイルへ展開したときの大きさを測り、md/base/core/convolve/ntt.md の表の形で出す。

Codeforces のソースの上限は 64 KiB (65,536 バイト) なので、畳み込みを使う道具が入るかどうかをここで見る。
大きさは、scripts/bundle.ts で読むヘッダを全部展開し、コメントを落として空行を詰めたバイト数。
スカラーの列は、名前に _scalar の付いた入口があればそれを読み、無ければ ntt_scalar.hpp を先に読んで、
使わない AVX2 の核の #include を --strip で外す。

使い方: python3 scripts/bundle_size.py
"""
import pathlib
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

ROOT = pathlib.Path(__file__).resolve().parent.parent
LIMIT = 64 * 1024
CONV = "neo/base/core/convolve/"
NTT, SCALAR = CONV + "ntt.hpp", CONV + "ntt_scalar.hpp"
STRIP = ["--strip", NTT, "--strip", "ntt_avx2"]

# (名前、既定の核で読むヘッダ、スカラーの核で読むヘッダ (核を使わないなら空)、スカラーの核で展開するときの引数)
ROWS = [
    ("998244353 の畳み込み (`convolve.hpp`)", [CONV + "convolve.hpp", NTT], [CONV + "convolve.hpp", SCALAR], []),
    ("任意の法の畳み込み (`crt.hpp`)", [CONV + "crt.hpp"], [CONV + "crt_scalar.hpp"], []),
    ("mod 2^64 の畳み込み (`mod2n.hpp`)", [CONV + "mod2n.hpp"], [CONV + "mod2n_scalar.hpp"], []),
    ("ワイルドカード一致 (`wildcard_pattern_matching.hpp`)", ["neo/algo/count/string/wildcard_pattern_matching.hpp"], ["neo/algo/count/string/wildcard_pattern_matching_scalar.hpp"], []),
    ("FPS の inv と exp (`fps.hpp`)", ["neo/base/core/poly/fps.hpp", NTT], [SCALAR, "neo/base/core/poly/fps.hpp"], STRIP),
    ("合成の逆 (`compose_inv.hpp`)", ["neo/base/core/poly/compose_inv.hpp", NTT], [SCALAR, "neo/base/core/poly/compose_inv.hpp"], STRIP),
    ("多項式の根 (`poly_roots.hpp`)", ["neo/algo/compute/poly/poly_roots.hpp", NTT], [SCALAR, "neo/algo/compute/poly/poly_roots.hpp"], STRIP),
    ("多変数の畳み込み (`multivariate.hpp`)", [NTT, CONV + "multivariate.hpp"], [SCALAR, CONV + "multivariate.hpp"], STRIP),
    ("多倍長整数 (`BigInt.hpp`)", ["neo/base/core/nt/BigInt.hpp"], [SCALAR, "neo/base/core/nt/BigInt.hpp"], STRIP),
    ("多倍長整数 (`BinaryBigInt.hpp`)", ["neo/base/core/nt/BinaryBigInt.hpp"], [SCALAR, "neo/base/core/nt/BinaryBigInt.hpp"], STRIP),
    ("入出力 (`Scanner.hpp` と `Printer.hpp`)", ["neo/base/core/io/Scanner.hpp", "neo/base/core/io/Printer.hpp"], [], []),
    ("入出力 (`ScannerSimd.hpp` と `PrinterSimd.hpp`)", ["neo/base/core/io/ScannerSimd.hpp", "neo/base/core/io/PrinterSimd.hpp"], [], []),
]


def drop_comments(src: str) -> str:
    """コメントを落とし、空行を詰める。文字列と文字の中は触らず、数の区切りの ' は文字の始まりと見なさない。"""
    out, i = [], 0
    while i < len(src):
        c = src[i]
        if src.startswith("//", i):
            j = src.find("\n", i)
            i = len(src) if j < 0 else j
        elif src.startswith("/*", i):
            i = src.index("*/", i + 2) + 2
        elif c == '"' or (c == "'" and not (i and src[i - 1].isalnum())):
            j = i + 1
            while src[j] != c:
                j += 2 if src[j] == "\\" else 1
            out.append(src[i:j + 1])
            i = j + 1
        else:
            out.append(c)
            i += 1
    return re.sub(r"\n{2,}", "\n", re.sub(r"[ \t]+\n", "\n", "".join(out)))


def size(headers: list[str], extra: list[str], tmp: pathlib.Path, name: str) -> int:
    for h in headers:
        if not (ROOT / h).is_file():
            sys.exit(f"{h} がありません。移したのなら、このスクリプトの ROWS のパスを直してください。")
    f = tmp / f"{name}.cpp"
    f.write_text("".join(f'#include "{h}"\n' for h in headers))
    cmd = ["npx", "tsx", "scripts/bundle.ts", str(f), "-I", str(ROOT), *extra]
    return len(drop_comments(subprocess.run(cmd, cwd=ROOT, check=True, capture_output=True, text=True).stdout).encode())


def main() -> None:
    with tempfile.TemporaryDirectory() as d, ThreadPoolExecutor(4) as pool:
        tmp = pathlib.Path(d)
        avx = [pool.submit(size, r[1], [], tmp, f"a{i}") for i, r in enumerate(ROWS)]
        sca = [pool.submit(size, r[2], r[3], tmp, f"s{i}") if r[2] else None for i, r in enumerate(ROWS)]
        cell = lambda n: f"{n:,}" + (" (超える)" if n > LIMIT else "")
        print("| 読むもの | 既定 (AVX2) | スカラー |\n| --- | ---: | ---: |")
        for r, x, y in zip(ROWS, avx, sca):
            print(f"| {r[0]} | {cell(x.result())} | {cell(y.result()) if y else 'なし'} |")


if __name__ == "__main__":
    main()
