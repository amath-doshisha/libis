# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Doxygen input adapter for MATLAB files and the internal MEX interface."""
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2] / "matlab"
OPERANDS = {
    "auto_component": "x,mode", "auto_unary": "x,mode", "auto_pair": "x,y,mode",
    "sort_index": "x,dim,descending,missingFirst,polar,anglePrecision",
    "eig_verify": "A[,prec_verify[,debug]]", "matgen_dhToda": "N,M,lambda,c",
    "enclose": "interval,operation,degree", "get_imulti": "lo[,hi]", "get": "x,type",
    "get_s": "x,format,digits", "complex": "re[,im]", "common_digits": "interval,base",
    "fix2": "x,digits", "fix10": "x,digits", "elementary": "x,name",
    "max": "x[,y]", "min": "x[,y]", "compare_scalar": "x,y,mode",
    "compare_bounds": "x,y,mode", "prod_axis": "x,1[,seed]", "sum_axis": "x,1",
    "extreme_axis": "x,maximum", "set_eye": "type,m[,n]",
}


def descriptions():
    result = {}
    for line in Path(__file__).with_suffix(".txt").read_text(encoding="utf-8").splitlines():
        if line and not line.startswith("#"):
            key, ja, en = line.split("|")
            if key in result or not ja or not en:
                raise ValueError(line)
            result[key] = (ja, en)
    return result


def commands():
    source = (ROOT / "multi_mex.c").read_text(encoding="utf-8")
    return dict((row[0], row[1:]) for row in re.findall(
        r"^\s*COMMAND\((\w+),(\d+),(\w+),(\d+),(\d+),([01])\)", source, re.M))


def render(path, lang):
    def tr(ja, en):
        return en if lang == "en" else ja

    source = path.read_text(encoding="utf-8")
    name = path.stem
    c = path.suffix == ".c"
    gateway = name == "multi_mex"
    handler = c and not gateway and name.startswith("multi_")
    key = name[6:] if handler else name
    labels = descriptions()
    brief = tr(*labels["c." + key if c and "c." + key in labels else key])
    lines = ["/** @file", "@ingroup matlab_api", "@brief " + brief, "",
             "@verbatim", path.relative_to(ROOT.parent).as_posix()]
    notes = []
    if c:
        symbol = "mexFunction" if gateway else name
        signature = re.search(r"^(?:static )?\w+[ *]+" + symbol + r"\(.*\)$", source, re.M)
        if not signature:
            raise ValueError(path)
        lines.append(signature.group())
        if handler:
            lo, hi, first, last, point = commands()[key]
            args = OPERANDS.get(key)
            if args is None:
                args = {("1", "1"): "x", ("2", "2"): "x,y",
                        ("2", "INT_MAX"): "type,dimensions..."}[lo, hi]
            lines.append(f"multi_mex('{key}',precision,rounding,{args})")
            inputs = lo if lo == hi else tr(f"{lo}～{hi}", f"{lo} to {hi}")
            if hi == "INT_MAX":
                inputs = tr(f"{lo}以上", f"at least {lo}")
            outputs = first if first == last else tr(f"{first}～{last}", f"{first} to {last}")
            notes.append(tr(f"共通3引数を除く入力数は {inputs}、出力数は {outputs}。",
                            f"Operand count excluding the three common inputs: {inputs}. Output count: {outputs}."))
            if point == "1":
                notes.append(tr("この内部命令は点専用。区間入力には MATLAB 側のメソッドを使う。",
                                "This internal command accepts points only. Use the MATLAB method for intervals."))
        if gateway:
            lines.extend(["multi_mex(command,precision,rounding,operands...)",
                          "deps = multi_mex('libis_dependencies')"])
            notes.append(tr("通常の先頭3入力は命令名、ビット精度、丸め方向（-1、0、1）。macOS、Linux、Win64 の依存先照会だけは1入力1出力で、GMP と MPFR のパスと版を返す。",
                            "Normal calls start with command, bit precision and rounding (-1, 0, 1). On macOS, Linux and Win64 the dependency query alone takes one input and one output and returns GMP and MPFR paths and versions."))
        if handler:
            dest, src = re.findall(r"mxArray\s*\*+([a-z]+)", signature.group())
            input_label = "the array `in`" if src == "in" else src
            notes.append(tr(f"nrhs は借用入力 {src} の数。先頭3項目は命令名、ビット精度、丸め方向。nlhs は要求された出力数で、結果を {dest} に格納する。",
                            f"nrhs counts borrowed inputs in {input_label}, starting with command, precision in bits and rounding mode. nlhs counts requested outputs in {dest}."))
    else:
        signature = re.search(r"^\s*function[ \t]+(.+)", source, re.M)[1]
        if not re.search(r"\b" + name + r"\s*\(", signature):
            raise ValueError((path, signature))
        lines.append(signature)
        if name == "multi":
            lines.extend(["x = multi.from([1 2], 'r', 'Precision', 128)",
                          "multi.zeros, multi.ones, multi.eye, multi.rand, multi.nan, multi.inf"])
            notes.append(tr("配列生成時は 'Type',t で型を選ぶ。既定は r。nan と inf は区間を受け付けない。",
                            "Select factory storage with 'Type',t. The default is r. The nan and inf factories reject intervals."))
        if name == "eig":
            notes.append(tr("区間では群の包含を代数的重複度だけ繰り返す。2出力には固有対の分離が必要。",
                            "For intervals repeat group enclosures by algebraic multiplicity. Two outputs require separated pairs."))
        if name == "eig_verify":
            lines.append("[V,d,EV,Ed] = eig_verify(A,prec,debug)")
        if name == "mldivide":
            notes.append(tr("スカラー係数なら要素除算する。非スカラーの多倍長係数行列は正方に限り、非空の区間行列系では収縮率の上界が1未満であることを検証する。",
                            "Scalar coefficients use elementwise division. Nonscalar multiprecision coefficients must be square. Nonempty interval matrix systems require a verified contraction bound below one."))
        if name == "get_s":
            notes.append(tr("結果はセル配列。書式は e、f、g（既定）、桁数は非負整数（既定5）。",
                            "Return a cell array. Choose e, f or g (default) and a nonnegative digit count (default 5)."))
        if name == "eig_verify":
            notes.append(tr("区間入力では V と d は複素矩形、EV と Ed は各実部・虚部の半径の上界。分離を検証できない場合はエラー。",
                            "For intervals V and d are complex rectangles. EV and Ed bound real and imaginary radii separately. Failure to verify separation raises an error."))
        if name in ("and", "or", "not"):
            notes.append(tr("ゼロと非ゼロ値の両方を含む区間は拒否する。",
                            "Reject intervals containing both zero and nonzero values."))
        if name in ("imulti0", "imulti1", "imulti_mid"):
            notes.append(tr("点入力はそのまま返す。", "Point inputs are returned unchanged."))
        if name in ("ldivide", "rdivide"):
            notes.append(tr("非空の区間演算では除数にゼロを含めない。",
                            "In nonempty interval division the divisor must exclude zero."))
        if name == "angle":
            notes.append(tr("区間入力は原点を含めない。", "Interval inputs must exclude the origin."))
        if name == "power":
            notes.append(tr("区間の負整数乗では底にゼロを含めない。", "For negative integer interval powers the base must exclude zero."))
        if name == "sort":
            lines.append("[b,i] = sort(multi([3 1 3]),'descend')  % i = [1 3 2]")
        if name in "plus minus times rdivide power eq ne lt le gt ge".split():
            notes.append(tr("先に型を揃え、長さ1の次元を拡張する。",
                            "Promote operands and expand singleton dimensions before evaluation."))
        if name in "sin cos tan sinh cosh tanh asin acos atan asinh acosh atanh exp log log10 log2 sqrt angle abs".split():
            notes.append(tr("d,z では最近接丸めを使う。区間入力では関数値の範囲を囲む。", "Types d and z require nearest rounding. Interval results enclose the function values."))
    lines.extend(["@endverbatim", *notes, "*/"])
    if gateway:
        lines.extend(["/** @defgroup matlab_api " + tr("MATLAB 関数と MEX 内部処理", "MATLAB functions and MEX internals"),
                      tr("d,z は倍精度、r,c は多倍長の点、R,C は区間。各組は実数、複素数の順。M ファイルは MATLAB の定義、C ファイルは内部処理を示す。",
                         "Pairs d,z (double), r,c (multiprecision points) and R,C (intervals) list real then complex storage. M files show MATLAB definitions. C files describe internals."),
                      "*/"])
    if c:
        # Keep C declarations while suppressing the original mixed-language comments.
        body = source.replace("/**", "/*")
        body = body.replace(signature.group(), "/** @brief " + brief + " */ " + signature.group(), 1)
        return body + "\n" + "\n".join(lines) + "\n"
    return "\n".join(lines) + "\n"


def build(executable):
    # Doxygen parses the literal @multi directory title as an unknown command.
    # Stage one source tree for browsing, keeping the original paths in manuals.
    config = sys.stdin.buffer.read()
    with tempfile.TemporaryDirectory(prefix="libis-matlab-") as temp:
        inputs = []
        for path in sorted(ROOT.rglob("*")):
            if path.suffix not in (".m", ".c") or not path.is_file():
                continue
            relative = path.relative_to(ROOT)
            if relative.parts[0] == "@multi":
                relative = Path("multi", *relative.parts[1:])
            target = Path(temp) / "matlab" / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, target)
            inputs.append('"' + target.as_posix() + '"')
        config += (f'\nSTRIP_FROM_PATH = "{ROOT.parent.as_posix()}/" "{Path(temp).as_posix()}/"\n').encode("utf-8")
        if not inputs:
            raise ValueError("Missing MATLAB sources")
        config += ("\nINPUT += " + " ".join(inputs) + "\n").encode("utf-8")
        subprocess.run([executable, "-"], input=config, check=True)


if __name__ == "__main__":
    if sys.argv[1] == "--build":
        build(sys.argv[2])
    else:
        path = Path(sys.argv[2]).resolve()
        relative = path.relative_to(next(p for p in path.parents if p.name == "matlab"))
        if relative.parts[0] == "multi":
            relative = Path("@multi", *relative.parts[1:])
        sys.stdout.buffer.write(render(ROOT / relative, sys.argv[1]).encode("utf-8"))
