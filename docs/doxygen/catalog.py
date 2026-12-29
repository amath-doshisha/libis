# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Build a bilingual, source-backed directory of public C definitions."""
from collections import defaultdict
from html import escape
from pathlib import Path
import re
import xml.etree.ElementTree as ET


def catalog(html, english):
    def label(ja, en):
        return en if english else ja

    symbols = set((html / "public-symbols.txt").read_text().split())
    functions = {}
    callers = defaultdict(set)
    sources = {p.name: p for p in Path("../src").rglob("*.c")}
    for xml in (html.parent / "xml" / html.name).glob("*_8c.xml"):
        tree = ET.parse(xml)
        source = sources.get(Path(tree.findtext("compounddef/compoundname")).name)
        if source is None:
            continue
        lines = source.read_text(encoding="utf-8").splitlines()
        for node in tree.iterfind('.//memberdef[@kind="function"]'):
            name = node.findtext("name")
            if name not in symbols:
                continue
            loc = node.find("location")
            start, end = int(loc.get("bodystart")), int(loc.get("bodyend"))
            body = "\n".join(lines[start-1:end]).partition("{")[2]
            body = re.sub(r'/\*.*?\*/|//[^\n]*|"(?:\\.|[^"\\])*"', "", body, flags=re.S)
            calls = set(re.findall(r'\b(\w+)\s*\(', body))
            for called in calls & symbols - {name}:
                callers[called].add(name)
            signature = node.findtext("definition") + node.findtext("argsstring")
            anchor = node.get("id")[len(xml.stem) + 2:]
            tokens = set(re.findall(r'\b(?:MPFR_RND[A-Z]+|mpfr_\w+|libis_get_round_mode|LIBIS_FAIL|NULL_EXC\d+|malloc|calloc|free)\b', body))
            functions[name] = (signature, xml.stem, anchor, tokens)
    if symbols != functions.keys():
        raise ValueError(f"Missing public definitions: {sorted(symbols-functions.keys())[:10]}")

    title = label("公開関数索引", "Public function index")
    note = label("関数名で検索できます。宣言をクリックすると定義の説明に移動します。演算や検査の記号と呼出元は実装本文の字句から抽出しています。マクロ展開や間接呼出は追跡していません。所有権や領域の重複可否は個別の説明を確認してください。",
                 "Find a name and follow its signature to the definition. The tokens and callers below come from a lexical scan of function bodies. Macro expansion and indirect calls are outside its scope. Check individual descriptions for ownership and overlap rules.")
    lang = "en" if english else "ja"
    with (html / "api-index.html").open("w", encoding="utf-8") as out:
        out.write(f'<!doctype html><html lang="{lang}"><meta charset="utf-8"><title>{title}</title>'
                  '<meta name="viewport" content="width=device-width,initial-scale=1">'
                  '<style>body{max-width:72em;margin:auto;padding:1em;font:16px/1.6 system-ui}'
                  'dt{margin-top:1em;border-top:1px solid #ccc}dd{margin:0}code{overflow-wrap:anywhere}'
                  'a{color:#075c91}dt:target{background:#fff2bc}</style>'
                  f'<a href="index.html">libis</a><h1>{title} ({len(symbols)})</h1><p>{note}</p><dl>')
        for name, (signature, page, anchor, tokens) in sorted(functions.items()):
            out.write(f'<dt id="{name}"><a href="{page}.html#{anchor}"><code>{escape(signature)}</code></a></dt>\n')
            if tokens:
                out.write('<dd>'+label("実装中の記号", "Implementation tokens")+' · <code>'+', '.join(sorted(tokens))+'</code></dd>')
            if callers[name]:
                links = [f'<a href="#{n}">{n}</a>' for n in sorted(callers[name])]
                out.write('<dd>'+label("呼出元", "Callers")+' · '+', '.join(links)+'</dd>')
        out.write('</dl></html>')
    index = html / "index.html"
    text = index.read_text(encoding="utf-8")
    nav = f'<p><a href="api-index.html">{title}</a></p>'
    index.write_text(text.replace('<div class="contents">', '<div class="contents">'+nav, 1), encoding="utf-8")
