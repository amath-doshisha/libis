# libis manuals

[日本語版](README.ja.md) · [Installation](../README.md)

- [Getting started and numerical checks](guides/manual.md)
- [Public API and naming conventions](guides/api.md)
- [Binary format and I/O](guides/binary.md)
- [Development with AI](guides/ai.md)
- [Use and redistribution](guides/license.md)

## Build the function reference

Install Doxygen, Python 3 and make. Run these commands at the repository root.

```sh
make docs
python3 -B test/docs/check.py --doxygen doxygen
```

Choose a language in `build/docs/index.html`. Open `build/docs/ja/index.html` for Japanese or `build/docs/en/index.html` for English. XML for validation goes in `build/docs/xml/`.
