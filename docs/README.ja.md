# libis マニュアル

[English](README.md) · [導入手順](../README.ja.md)

- [利用ガイドと数値検証](guides/manual.ja.md)
- [公開 API と命名規則](guides/api.ja.md)
- [バイナリ形式と入出力](guides/binary.ja.md)
- [AI を使った開発](guides/ai.ja.md)
- [利用・再配布条件](guides/license.ja.md)

## 関数リファレンスの生成

Doxygen、Python 3、make を用意し、リポジトリのルートで次を実行します。

```sh
make docs
python3 -B test/docs/check.py --doxygen doxygen
```

生成後は `build/docs/index.html` で言語を選択します。日本語版は `build/docs/ja/index.html`、英語版は `build/docs/en/index.html` です。検査用 XML は `build/docs/xml/` に保存します。

生成したトップページの **MATLAB 関数と MEX 内部処理** から、`matlab/` 以下の各 M・C ファイルの説明と定義を参照できます。内部命令の角括弧は省略可能な引数を表します。演算引数の前に共通の3引数を置きます。区間演算には MATLAB 側のメソッドを使用してください。

ファイル追加時は `docs/doxygen/matlab.txt` の日英両方を更新してください。共通の処理は同じキーを使い、MEX の動作が異なる場合は `c.` を付けて区別します。演算引数名は `docs/doxygen/matlab.py`、個数は `matlab/multi_mex.c` で管理し、上記の生成試験で掲載漏れを確認します。
