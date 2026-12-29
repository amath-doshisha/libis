# libis の利用・再配布に関する告知

[English](NOTICE.md)

Copyright (c) 2015-2026 Koichi Kondo

libis の独自部分には MIT License を適用します。対象は本版の独自コード、サンプル、テスト、文書です。[MIT 許諾文](LICENSE)を保持してください。[第三者著作物](THIRD-PARTY.ja.md)には各条件が適用されます。旧バイナリに遡及適用しません。検証用配布物は外部配布保留です。

## MATLAB / MEX

libis 独自の MATLAB コードと MEX インターフェースのソースには MIT License が適用されます。この許諾は MathWorks 提供物には適用されません。MATLAB 向けにはソースのみを提供し、MEX は利用者が生成します。

MATLAB® と MathWorks® は The MathWorks, Inc. の登録商標です。libis は独立したプロジェクトです。

MathWorks 提供物の著作権は The MathWorks, Inc. または各権利者に帰属します。MathWorks のソフトウェアおよび提供コードには、利用者の契約条件が適用されます。生成した MEX 全体を MIT License の対象とみなさないでください。

## GMP・MPFR の利用と再配布

**libis uses GMP and GNU MPFR under GNU LGPL version 3.** 両ライブラリには GNU LGPL 第3版を選択する。libis 独自部分は MIT License を適用する。依存物は同梱せず、利用者が別途導入した互換版と交換できる動的リンクを原則とする。

本書とともに GPL-3.0.txt、LGPL-3.0.txt、README.md を保持する。原本は cmake/licenses/、CMake 導入先と C 版 ZIP は share/doc/libis/licenses/、コピー導入と MATLAB 版 ZIP は licenses/ にある。静的リンク済みバイナリは、対応ソース・再リンク用の提供物と権利条件を確認するまで配布しない。告知文だけでは再配布の条件を満たさない。

GMP・MPFR とその利用には GNU LGPL 第3版が適用される。ヘッダー由来のコードを含む場合は第3条を、結合著作物を提供する場合は第4条を確認する。各コピーに両ライブラリの使用と適用条件を明示し、GNU GPL と GNU LGPL の両原文を添付する。実行中に著作権を表示する場合は、両ライブラリの著作権表示と両原文の参照先を含める。

ライブラリ部分の変更や、変更のデバッグに必要なリバースエンジニアリングを制限しない。第4条(d)(1) を用いる場合は利用者の環境で互換性のある変更版への交換を試験する。

## MT19937 の再配布条件

ソースでは mt19937ar.c と mt19937ar.h の冒頭の表示を保持する。静的・共有ライブラリ、実行ファイル、MEX を再配布するときは、以下の全文を資料に含める。原著作者の氏名を事前の書面による許可なく派生製品の推薦・宣伝に使用しない。

CMake のインストール先と C 版 ZIP は share/doc/libis/、MATLAB 版 ZIP は直下の THIRD-PARTY.txt にも全文を収録する。単体ファイルを渡す際にも本書などの告知資料を添付する。

```text
Copyright (C) 1997 - 2002, Makoto Matsumoto and Takuji Nishimura,
All rights reserved.
Copyright (C) 2005, Mutsuo Saito,
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions
are met:

  1. Redistributions of source code must retain the above copyright
     notice, this list of conditions and the following disclaimer.

  2. Redistributions in binary form must reproduce the above copyright
     notice, this list of conditions and the following disclaimer in the
     documentation and/or other materials provided with the distribution.

  3. The names of its contributors may not be used to endorse or promote
     products derived from this software without specific prior written
     permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED.  IN NO EVENT SHALL THE COPYRIGHT OWNER OR
CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

## GeneralHashFunctions の取得記録

- [作者の配布ページ](https://www.partow.net/programming/hashfunctions/index.html)から [C 版 ZIP](https://www.partow.net/downloads/GeneralHashFunctions_-_C.zip) を 2026-12-28 に取得。SHA-256 は `2879f02a169e9494a4111bc6e2f00412d5dd3b919f8f6ac2b2eb5b3180e12c07`。
- アーカイブ内の GeneralHashFunctions.c、GeneralHashFunctions.h、HashTest.c の MIT 表記を確認。各ファイルに MIT 許諾文を収録した。libis では従来の1引数 API と関数ポインター型を維持し、入力長は最初の NUL までを strlen で求める。日英の関数説明を保持し、テストの出力と終了値を libis に合わせた。
- この記録は今回取り込んだソースに適用する。旧版から生成した静的ライブラリ、MEX、ZIP のライセンスは変更しない。

## 配布物の点検手順

1. LICENSE、NOTICE.md、THIRD-PARTY.md、ライセンス原文を揃える。CMake は MT19937 と GeneralHashFunctions の冒頭の告知を抽出し、GNU 依存物の案内を加えた THIRD-PARTY.txt も生成する。
2. 配布対象のコミット、OS・CPU、依存物の版・リンク方式と同梱の有無を記録する。MEX は matlab/DISTRIBUTION.md の確認手順に従う。CMake で MEX を導入した場合は本書と同じ場所に DISTRIBUTION.md がある。
3. 空のディレクトリでインストール先と ZIP の内容を確認する。ホームディレクトリの絶対パス、個人設定、試験出力は除外する。作業ツリー全体を圧縮しない。
