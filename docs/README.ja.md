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
