# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Check bilingual licensing guidance and the documents linked from each edition."""
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
REFERENCES = {"LICENSE", "NOTICE.md", "THIRD-PARTY.md", "matlab/DISTRIBUTION.md",
              "cmake/licenses/README.md", "cmake/licenses/MT19937.txt",
              "cmake/licenses/GeneralHashFunctions.txt", "cmake/licenses/GPL-3.0.txt",
              "cmake/licenses/LGPL-3.0.txt"}


def require(text, terms, page):
    for term in terms:
        if term not in text:
            raise ValueError(f"{page}: missing {term}")


def dependency_policy():
    pages = {
        "README.ja.md": ("別途導入", "直接動的リンク"),
        "README.md": ("Install GMP and MPFR separately", "direct dynamic links"),
        "NOTICE.ja.md": ("第3条", "第4条", "リバースエンジニアリング", "両原文"),
        "THIRD-PARTY.md": ("Homebrew", "MSYS2", "vcpkg", "Ubuntu", "libgmp.so.10",
                           "libmpfr.6.dylib", "mpfr-6.dll", "6.3.0", "4.2.1", "4.2.2"),
        "cmake/licenses/README.md": ("MIT License", "§3", "§4(d)(0)", "§4(d)(1)",
                                     "Minimal Corresponding Source", "Installation Information"),
        "docs/guides/license.ja.md": ("第4条(d)(1)", "第4条(d)(0)", "別途導入", "再リンク"),
        "docs/guides/license.md": ("§4(d)(1)", "§4(d)(0)", "separately", "relinkable"),
        "lib/README.ja.md": ("LIBIS_DEPENDENCY_LINKAGE=SHARED", "再リンク", "インポートライブラリ"),
        "matlab/README.ja.md": ("libis_dependencies", "libis-deps", "PATH", "LD_LIBRARY_PATH",
                             "GMP のみ交換", "MPFR のみ交換", "両方交換"),
        "matlab/DISTRIBUTION.ja.md": ("直接動的リンク", "第4条(d)(1)", "第4条(d)(0)", "MathWorks"),
    }
    pages["NOTICE.md"] = ("§3", "§4", "reverse engineering", "GPL", "LGPL")
    pages["lib/README.md"] = ("LIBIS_DEPENDENCY_LINKAGE=SHARED", "relink")
    pages["matlab/README.md"] = ("libis_dependencies", "libis-deps", "PATH", "LD_LIBRARY_PATH")
    pages["matlab/DISTRIBUTION.md"] = ("§4(d)(1)", "§4(d)(0)", "MathWorks")
    for key in ("THIRD-PARTY", "cmake/licenses/README"):
        pages[key + ".ja.md"] = pages[key + ".md"]
    for page, terms in pages.items():
        text = (ROOT / page).read_text(encoding="utf-8")
        require(text, ("GMP", "MPFR", *terms), page)
        if "本体へのライセンス付与は別途行う" in text:
            raise ValueError(f"{page}: obsolete pre-MIT statement")


def inquiry_policy(text):
    page = "matlab/DISTRIBUTION.ja.md"
    rules = {
        "独自ソースのみ・疑義なし": ("適用契約", "開発目的", "出所", "正式な問い合わせも書面回答も必須としない。"),
        "未確認・疑義あり": ("対象部分の提供を保留する。", "契約担当者", "解消しない場合は MathWorks に正式に問い合わせる。"),
        "MEX の外部提供を再検討": ("方針変更", "再配布条件", "必要に応じて MathWorks に問い合わせる。"),
    }
    for case, terms in rules.items():
        rows = [line for line in text.splitlines() if line.startswith("|" + case + "|")]
        if len(rows) != 1:
            raise ValueError(f"{page}: expected one decision for {case}")
        require(rows[0], terms, case)


def matlab_scope():
    # Verify both languages independently, including the generated candidate guide.
    ja = ("独自の MATLAB コードと MEX インターフェースのソースには MIT License が適用されます。",
          "MathWorks 提供物には適用されません。", "MEX は利用者が生成します。")
    en = ("MIT License covers the original MATLAB code and MEX interface source",
          "does not cover MathWorks materials.", "Users build MEX files locally.")
    for name, japanese in editions():
        text = (ROOT / name).read_text(encoding="utf-8")
        require(text, ja if japanese else en, name)
        if name.startswith("matlab/INSTALL"):
            require(text, ("検証専用" if japanese else "Do not redistribute this kit.",), name)


def editions():
    for base in ("README", "NOTICE", "THIRD-PARTY", "matlab/README", "matlab/INSTALL",
                 "matlab/DISTRIBUTION", "cmake/distribution/matlab", "docs/guides/license"):
        for suffix in ("", ".ja"):
            yield base + suffix + (".template" if base.endswith("/matlab") else ".md"), bool(suffix)


def attribution():
    ja = "MATLAB® と MathWorks® は The MathWorks, Inc. の登録商標です。"
    en = "MATLAB® and MathWorks® are registered trademarks of The MathWorks, Inc."
    for name, japanese in editions():
        if name.startswith("README"):
            continue
        text = (ROOT / name).read_text(encoding="utf-8")
        if text.count(ja if japanese else en) != 1:
            raise ValueError(f"{name}: missing or duplicate trademark attribution")
        if name.startswith("NOTICE"):
            require(text, ("各権利者に帰属" if japanese else "or its licensors retain copyright",), name)


def check():
    attribution()
    matlab_scope()
    dependency_policy()
    inquiry_policy((ROOT / "matlab/DISTRIBUTION.ja.md").read_text(encoding="utf-8"))
    for lang, grant, hold in (("", "libis の独自部分には MIT License を適用します。", "外部配布は保留中"),
                                ("en", "Original libis code and documentation are licensed under the MIT License.", "External distribution is on hold")):
        ext = ".md" if lang else ".ja.md"
        edition = "README.md" if lang else "README.ja.md"
        readme = (ROOT / edition).read_text(encoding="utf-8")
        require(readme, ("](LICENSE)", f"](NOTICE{ext})", f"](THIRD-PARTY{ext})"), edition)
        folder = ROOT / "docs/guides"
        page = folder / ("license" + ext)
        require(readme, (grant, hold, f"]({page.relative_to(ROOT).as_posix()})"), "README")
        for name in ("manual" + ext, "ai" + ext):
            require((folder / name).read_text(encoding="utf-8"), (f"](license{ext})", hold), name)
        guide = page.read_text(encoding="utf-8")
        require(guide, (grant, hold, "MIT License", "MT19937", "GeneralHashFunctions",
                        "2688a5e8", "f1191057", "Common Public License", "GMP", "MPFR",
                        "GNU LGPL v3", "MEX", "redistribution", "hold", "BUILD.json",
                        "share/doc/libis/", "THIRD-PARTY.txt"), page)
        refs = {(folder / name).resolve().relative_to(ROOT).as_posix()
                for name in re.findall(r"\]\(([^)]+)\)", guide)}
        expected = {n.replace(".md", ext) for n in REFERENCES}
        expected.add("docs/guides/license.ja.md" if lang else "docs/guides/license.md")
        if refs != expected or not all((ROOT / name).is_file() for name in refs):
            raise ValueError(f"{page}: missing or unexpected resources {refs ^ expected}")
        install = ROOT / "cmake/distribution" / ("INSTALL" + ext)
        require(install.read_text(encoding="utf-8"), (grant, hold, "../../LICENSE",
                f"../../THIRD-PARTY{ext}", f"../licenses/README{ext}"), install)


if __name__ == "__main__":
    check()
