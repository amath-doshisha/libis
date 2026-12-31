# libis for MATLAB · Release

[English](README.md)

libis 独自の MATLAB コードと MEX インターフェースのソースには MIT License が適用されます。この許諾は MathWorks 提供物には適用されません。MATLAB 向けにはソースのみを提供し、MEX は利用者が生成します。

MATLAB® と MathWorks® は The MathWorks, Inc. の登録商標です。libis は独立したプロジェクトです。

<!-- dependencies begin -->
### GMP・MPFR の導入と交換

利用者が同一 ABI の共有ライブラリを別途導入する。交換試験では MATLAB を終了し、通常版と変更版を別のディレクトリに置く。MATLAB 本体のファイルは変更しない。

- macOS では MEX と同じ場所に libis-deps を作り、libgmp.10.dylib と libmpfr.6.dylib を置く。
- Windows では対象構成の DLL を置いたディレクトリを MATLAB 起動時の PATH の先頭に加える。MSVC・clang-cl と MSYS2 の DLL は混在させない。
- Linux では libgmp.so.10 と libmpfr.so.6 のディレクトリを起動時の LD_LIBRARY_PATH に指定する。

新規 MEX を選択し、`d = multi_mex('libis_dependencies')` で両方の実ロード先と版を確認する。通常版、GMP のみ交換、MPFR のみ交換、両方交換の各条件で MATLAB を再起動し、同じ数値試験を行う。

<!-- dependencies end -->

MEX 未提供。手元で生成します。

ソース一式ではローカル MEX を生成します。検証専用 ZIP では同梱の MEX を確認します。担当者向けの検証手順はソース一式の `matlab/BUILD.ja.md` にあります。

<!-- instructions begin -->

<!-- environment section -->

MATLAB で環境を確認する。R2017b と R2018a は複素数 API の指定であり、使用する MATLAB の版名ではない。

```matlab
disp(['R' version('-release')])
disp(computer('arch'))
disp(mexext)
```

<!-- source section -->

<a id="build-from-source"></a>

### ソースからの導入

master 一式と Python 3.9+、JVM を有効にした MATLAB が必要。macOS は otool、install_name_tool、codesign、nm、Windows と Linux は llvm-nm と llvm-readobj を MATLAB から起動できるよう PATH を設定する。CMake で使用するコンパイラを準備します。事前検査では書き込みと CMake 構成を確認し、その後の make で MEX を生成します。

<a id="platform-commands"></a>

MATLAB ではオプション名に `--` を付けません。旧書式も使用できます。端末では `--` を付けます。

MATLAB ではソース直下で `libis('setup')` を実行します。使用中の MATLAB のリリースを自動取得します。対話時はデスクトップの選択画面か端末で親を指定します。6環境のスクリプトと同様に `libis('copy','parent',folder)` で親、`dest` で最終先を指定できます。オプションと値は別引数にします。`overwrite` は setup、copy、install 専用です。`check` は事前検査、`dry-run` は引数確認のみです。

**コピー先の選択**　6環境の `setup`・`copy`・`install` は、親フォルダを選ぶとその下の `libis/1.1.0` に導入します。既に `libis` またはその下の同じ版を選んだときは重ねて付けません。`--gui` はフォルダ選択画面を開きます。画面が使えない場合と通常の端末実行では絶対パスを入力します。Enter は MATLAB の userpath、q は中止です。パスを指定しない場合、`--batch` と MATLAB -batch では確認なしで `userpath/libis/1.1.0` を使います。

**端末で親フォルダを指定する場合は `--parent` を使います。** macOS ではソース直下で次のどちらかを実行します。1行目は `~/Documents/MATLAB/libis/1.1.0`、2行目は `~/MATLAB-Drive/libis/1.1.0` が導入先です。既存の親フォルダを指定してください。

```sh
./setup/macos-brew.sh setup --batch --parent "$HOME/Documents/MATLAB" --check
./setup/macos-brew.sh setup --batch --parent "$HOME/MATLAB-Drive/libis" --check
```

`--check` は事前検査だけを行います。表示された `Copy destination` を確認し、同じ行から `--check` を外して導入します。両方に導入した場合、最後に成功した `setup` の選択が有効になります。

**最終フォルダを直接指定する場合**は `--parent` の代わりに `--dest "$HOME/MATLAB-Drive/libis/1.1.0"` のように指定します。版番号は自動で付きません。既定以外の場所での更新・削除には同じ最終パスを指定します。`Not a recognizable libis runtime copy.` と表示されたら、親フォルダを `--dest` に渡していないか確認してください。親フォルダ内の既存ファイルを削除する必要はありません。


ソース直下で `libis('setup')` を実行し、コピー先を選びます。**userpath 直下の libis.m と libis.json は確認なしで上書きされます。** 必要な旧ファイルは先に退避してください。

コードの先頭に `libis('start')` と書きます。毎回自動起動したい場合だけ、自分の startup.m にも同じ1行を書いてください。導入処理は startup.m を編集しません。旧登録は利用者自身で整理してください。

最後に成功した setup または select が libis.json の root を選択します。ローカルと MATLAB Drive に別々のコピーを保持できます。番号付きなら選択した親の下だけで開発版を含む最新の互換版を選び、番号なしなら指定先を使います。copy と install は選択を変更しません。同じコピーへの start は設定を読み直し、起動済みなら再ロードしません。

**既存コピーの切替と削除**　作業を保存し、multi 値を解放して libis('stop') を実行します。ソース直下の対話 MATLAB で次を実行します。folder と destination は絶対パスです。省略すると選択画面または入力待ちになります。

```matlab
libis('select',folder,'check')
libis('select',folder)
libis('purge',destination,'check')
libis('purge',destination)
```

select は番号付きの libis 親または固定コピーを指定します。MATLAB 内の通常の `select` は導入記録、MEX・実行ファイル・依存関係を静的に照合します。検証用 MATLAB は起動しません。同じ設定ならそのまま終了します。変更時は旧設定を控え、select と入力すると userpath/libis.json だけを置換します。再ビルド・再コピーはありません。入口がソースと異なる場合は setup が必要です。

静的検査の成功だけでは実行を保証できません。変更前に実ロードと演算を試す場合は select に MATLAB では `check`、端末では `--check` を指定します。別 MATLAB で検査し、設定を変更しません。切替後は libis('start') と libis('status') で実体を確認するまで旧コピーを残してください。失敗時は作業を保存し、必要なら startup.m の起動行を一時的に外して再起動し、ソース直下で旧フォルダと旧プロファイルを select し直してください。自動で設定は戻りません。

purge は未選択の管理コピー1件の最終フォルダを指定します。他の MATLAB を閉じ、表示された対象を確認してください。purge と入力すると元に戻せない削除を実行します。同期先の削除は他の端末にも反映され得ます。選択中のツリー、導入記録のないコピー、改変されたコピーは削除できません。Linux では使用中の MEX の検査に fuser が必要です。どちらの操作も Enter で取消です。MATLAB の `check`、端末の `--check` は検査のみです。

関数の先頭では `libis('start')`、解除時は `libis('stop')` を使います。どちらも正常時は無表示です。`libis('start','verbose')` と `libis('stop','verbose')` は操作後の状態とパスを `libis('status')` と同じ形式で表示します。解除後も選択先は保持されます。

ソースからローカルビルドを起動すると、フォルダー移動後も `libis` を使えます。`stop` は起動時に追加したソース直下のパスを外します。事前に自分で追加したパスは残ります。

**ヘルプの表示**　ソース直下で設定スクリプトに `help` を付けると、英語で操作と使用例を表示します。`help ja` で日本語、`help ja full` で日本語の全オプションを表示します。`--help` と `-h` も使えます。MATLAB では `libis('help','ja','full')` を使います。

**状態の確認**　`libis('status')` は現在のセッションを表示します。ソース直下の `libis('status','fresh')` と端末の `status --fresh` は別の MATLAB で検査します。

端末の `status` は新しい MATLAB を検査して JSON を出力します。`status --summary` は状態とパスを表示します。`start --selected --summary` は選択したコピーの起動後に同じ形式で表示します。`--summary` は端末専用で `--check` と併用できません。`--verbose` は診断ログ用です。対話型の status は起動した MATLAB 自身を検査します。解除はその MATLAB で `libis('stop')` を実行します。

対話起動後はフォルダーを移動しても `libis('stop')` まで入口を保持します。移動先にも libis.m がある場合は `which libis -all` で確認してください。単独の `build --check` は１回の MATLAB 起動でリリースの判定と検査を行います。

**端末で導入済みのコピーを切り替える**　ソース直下の対話端末で、次のどちらかを実行します。空白を含む場合は `"$HOME/My Drive/libis"` のように書きます。

```sh
./setup/macos-brew.sh select ~/MATLAB-Drive/libis
./setup/macos-brew.sh select ~/Documents/MATLAB/libis
```

`select PATH` は `select --console --dest PATH` と同じです。操作名の直後に絶対パスを指定します。表示された対象を確認し、引用符なしで `select` と入力して確定します。Enter だけで取り消せます。末尾に `--check` を付けると、選択を変更せずに読み込みを検査します。

**端末での削除**　`purge --check --dest PATH` で対象を確認します。`PATH` は未選択のコピー1件の最終フォルダです。削除するには `purge --console --dest PATH` を実行し、確認画面で引用符なしで `purge` と入力します。Enter だけで取り消せます。

端末の `select` と `purge` は環境確認のために MATLAB を起動します。`--console` でパスを省略すると絶対パスを質問します。確認中に環境や対象が変わった場合は、再度検査してください。

**端末からの起動**　`start` は既定でソースを使います。`start --selected --console` は `userpath/libis.json` の選択先で対話セッションを開きます。`--selected` と `--dest` は併用できません。廃止した `enable` と `disable` は `--dry-run` でも移行方法を表示します。


**端末で実行する場合**

ソース直下で目的に合う1行だけを選びます。表の各行は独立した例です。端末の setup・build・update は、選択した MATLAB からリリース番号を自動取得します。明示する場合は --release、次に環境変数 LIBIS_MATLAB_STABLE が優先されます。複数の MATLAB がある場合は --matlab で実行ファイルを指定できます。MSYS2 は実験用です。

**macos-brew**

|操作|コマンド|
|---|---|
|setup|`./setup/macos-brew.sh setup --release R2026b --gui`|
|build|`./setup/macos-brew.sh build --release R2026b --batch`|
|start|`./setup/macos-brew.sh start --gui`|
|copy|`./setup/macos-brew.sh copy`|
|install|`./setup/macos-brew.sh install`|
|update|`./setup/macos-brew.sh update --release R2026b --gui`|
|uninstall|`./setup/macos-brew.sh uninstall`|
|status|`./setup/macos-brew.sh status`|

**macos**

|操作|コマンド|
|---|---|
|setup|`./setup/macos.sh setup --release R2026b --gui`|
|build|`./setup/macos.sh build --release R2026b --batch`|
|start|`./setup/macos.sh start --gui`|
|copy|`./setup/macos.sh copy`|
|install|`./setup/macos.sh install`|
|update|`./setup/macos.sh update --release R2026b --gui`|
|uninstall|`./setup/macos.sh uninstall`|
|status|`./setup/macos.sh status`|

**linux**

|操作|コマンド|
|---|---|
|setup|`./setup/linux.sh setup --release R2026b --gui`|
|build|`./setup/linux.sh build --release R2026b --batch`|
|start|`./setup/linux.sh start --gui`|
|copy|`./setup/linux.sh copy`|
|install|`./setup/linux.sh install`|
|update|`./setup/linux.sh update --release R2026b --gui`|
|uninstall|`./setup/linux.sh uninstall`|
|status|`./setup/linux.sh status`|

**windows-ucrt64**

|操作|コマンド|
|---|---|
|setup|`./setup/windows-ucrt64.sh setup --release R2026b --gui`|
|build|`./setup/windows-ucrt64.sh build --release R2026b --batch`|
|start|`./setup/windows-ucrt64.sh start --gui`|
|copy|`./setup/windows-ucrt64.sh copy`|
|install|`./setup/windows-ucrt64.sh install`|
|update|`./setup/windows-ucrt64.sh update --release R2026b --gui`|
|uninstall|`./setup/windows-ucrt64.sh uninstall`|
|status|`./setup/windows-ucrt64.sh status`|

**windows-clang64**

|操作|コマンド|
|---|---|
|setup|`./setup/windows-clang64.sh setup --release R2026b --gui`|
|build|`./setup/windows-clang64.sh build --release R2026b --batch`|
|start|`./setup/windows-clang64.sh start --gui`|
|copy|`./setup/windows-clang64.sh copy`|
|install|`./setup/windows-clang64.sh install`|
|update|`./setup/windows-clang64.sh update --release R2026b --gui`|
|uninstall|`./setup/windows-clang64.sh uninstall`|
|status|`./setup/windows-clang64.sh status`|

**windows-msvc**

|操作|コマンド|
|---|---|
|setup|`.\setup\windows-msvc.ps1 setup --release R2026b --gui`|
|build|`.\setup\windows-msvc.ps1 build --release R2026b --batch`|
|start|`.\setup\windows-msvc.ps1 start --gui`|
|copy|`.\setup\windows-msvc.ps1 copy`|
|install|`.\setup\windows-msvc.ps1 install`|
|update|`.\setup\windows-msvc.ps1 update --release R2026b --gui`|
|uninstall|`.\setup\windows-msvc.ps1 uninstall`|
|status|`.\setup\windows-msvc.ps1 status`|

<a id="compatibility"></a>

**名前の競合**

ソース直下で `libis('help')` を実行すると操作一覧を確認できます。対話中に `libis('copy','macos-brew')` を実行すると親フォルダを問い合わせます。問い合わせずに既定先を使うには `libis('copy','macos-brew','batch')` を実行します。

`which libis -all` と `whos libis` で同名関数や変数を確認します。変数は必要に応じて別名で保存し、使用するソース直下の `libis.m` が選ばれていることを確認します。

**ソース直下からの自動化**

[環境別コマンド](../README.ja.md#automatic-matlab)の代わりに、MATLAB の現在のフォルダをソース直下にして次から1行を選べます。macos-brew は使用する環境名に変更します。R2026b は省略できます。指定する場合は実際の MATLAB リリースと一致させます。`libis('start')` は現在のセッションで実行します。管理操作は Python 経由で同じ MATLAB の別プロセスを起動できる環境が必要です。生成、統合導入、更新、削除の前には自動設定を解除し、作業を保存して再起動します。

```matlab
libis('build','macos-brew','R2026b')
libis('start')
libis('copy','macos-brew')
libis('install','macos-brew')
libis('setup','macos-brew')
libis('setup','macos-brew','overwrite')
libis('update','macos-brew','R2026b')
libis('status','macos-brew')
libis('uninstall','macos-brew')
```

|MATLAB 操作（引数は省略）|処理と現在のセッションへの影響|
|---|---|
|`build`|別プロセスで生成し、現在のセッションでも読み込む|
|`start`|現在のセッションだけで読み込む|
|`copy`|実行用コピーを作成する|
|`install`|コピーのみ（選択は維持）|
|`setup`|生成・コピー・選択|
|`update`|既存コピーを更新し、登録済みなら独立した起動で検査する|
|`status`|現在のセッションを確認する。`libis('status','fresh')` または環境名を指定した場合は別プロセスを確認する。|
|`uninstall`|起動時の参照を外した後、未変更の管理コピーを削除する|

MATLAB または端末で setup、copy、install を再実行すると、同じ matlab/runtime.sha256 のコピーでは現環境の MEX を上書きします。ビルド記録と依存リンクは必要な変更だけを反映し、生成日時だけの差は無視します。MATLAB の `overwrite`、端末の `--overwrite` は配布ファイル全体を置き換えます。旧ファイルは表示された退避先の previous に残ります。中断した場合は .pending と退避先を保管し、変更内容を確認してください。手動コピーと追加ファイルを自動削除対象にはしません。

現在の MATLAB で読み込んだ場所は `which multi_mex -all`、動作は `libis_check` で確認します。別のコピーに切り替える前に `libis('stop')` を実行します。

コピー先を変えるときは copy、install、setup、update、start、uninstall の対応する関数の末尾に絶対パスを追加します。

- macos-brew と linux は Ninja、macos は Unix Makefiles と既定の $HOME/local を使います。必要に応じて GMP_ROOT と MPFR_ROOT を設定します。MSVC は Visual Studio 2022 と VCPKG_ROOT、MSYS2 は対応シェルと Ninja を用います。各環境の端末から MATLAB を起動して設定を引き継ぎます。
- ホーム配下でソース外の書込み可能な userpath が1つ必要です。
- ログは ~/.libis/logs、コピーの照合記録は ~/.libis に保存します。削除は自動化で作成した未変更のコピーだけが対象です。他のセッションを閉じ、解除後に実行します。自動起動を確認できない場合は手順7.9.4で実際の検索先を確認します。GUI とコンソールの初期化通知を最大120秒待ちます。時間超過時は開いたウィンドウを確認し、重複起動を避けます。

`libis('start')` と `libis('build',...)` の有効化処理では、今回一時的に追加した `setup/` を終了時に検索パスから外します。計算用のパスは残ります。既存の `setup/` と利用者が追加した検索パスは維持します。有効化に失敗した場合は、開始前の検索パスと有効化情報を復元します。別の版に切り替える前に、現在の版で `libis('stop')` を実行します。

旧補助関数は廃止しました。以前のスクリプトから互換フォルダのパス設定を外し、`libis` に操作名を渡してください。コピー先を省略するときは空文字を渡さず、引数自体を省きます。ソース版を明示して起動するにはソース直下で `libis('start',pwd)`、別プロセスで診断するには `libis('status','auto')` を使います。現在のセッションの確認は `libis('status')` です。

**移行と復元**

環境を一意に判定できる場合は `libis('status','auto')`、`libis('build','R2026b')` のように環境の自動判定を使えます。MATLAB の `parent`、`dest`（端末では `--parent`、`--dest`）では環境名を省略できます。コピー先を位置引数で指定する場合は環境名も指定します。ただし `libis('start',destination)` は操作名の後にコピー先の絶対パスだけを受け取ります。次の例は macos-brew 用です。ソース外の既存の親フォルダを選び、各行を必要なときだけ使います。

```sh
./setup/macos-brew.sh install --dest "$HOME/libis-local"
./setup/macos-brew.sh status
./setup/macos-brew.sh update --release R2026b --dest "$HOME/libis-local"
./setup/macos-brew.sh uninstall --dest "$HOME/libis-local"
```

<a id="update-session"></a>

更新前に自分の startup.m の起動行を一時的に外し、作業を保存して再起動します。ソース直下で既定先または指定先の一方を実行してください。

```matlab
libis('update','macos-brew','R2026b')
```

指定先では `update` の第4引数に版フォルダの絶対パスを指定します。

```matlab
libis('update','macos-brew','R2026b',destination)
```

成功後は必要に応じて起動行を戻します。今回だけ明示する場合はソース直下で `libis('start',destination)` を使います。

<a id="input-checks"></a>

**MATLAB 起動前の入力検査**

端末の `setup`、`build`、`update`、`copy`、`install` は、`--check` を付けた場合も MATLAB の起動前に実行用と開発用の照合一覧を検査します。`--dry-run` は引数の確認だけです。中断した更新のオフライン復旧は入力検査より先に行います。

入力検査で停止したら、表示されたファイル名と一覧名を確認します。利用者が追加した試験はソースの外に保管し、配布ファイルの不足や変更があれば同じ版の信頼できるソース一式を復元します。照合一覧を手動で書き換えたり、中断記録を削除したりせず、元のコマンドを再実行します。ソース直下で入力だけを再検査するには `python3 -B cmake/distribution/master.py verify --build-inputs` を実行します。Windows では `python3` を `python` に置き換えます。

<a id="initial-recovery"></a>

**初回導入の中断からの復旧**

1. 前の処理と MATLAB を終了します。元のソース、MATLAB の版・CPU、コピー先を変えず、端末で同じ `copy`、`install` または `setup` を再実行します。`--release` とコピー先（`--parent` または `--dest`）も元の指定を使います。`--check` は再開しません。
2. コピー先と照合記録を検査します。中断時は .pending を保管してください。旧方式の startup.m と startup-*.bak は自分で確認し、旧登録の中断記録は自動変換しません。

読み込み検査で停止した場合は `~/.libis/logs` を確認し、原因を解消してから再実行します。記録済みのコピーは照合後に再利用します。選択先を変更するのはこの3操作のうち `setup` だけです。いずれも `startup.m` を編集・復元しません。

**MATLAB Drive**　ビルド検査はソース内の UUIDv4 形式のタグを識別します。実行用コピーの照合では、祖先フォルダーにも正規の `.MATLABDriveTag` が必要です。タグはリンク数1の通常ファイルで、内容は UUIDv4 の文字列36バイトに限ります。タグは手で削除しないでください。照合に失敗した場合はファイルの欠落・変更、他の隠しファイル、タグの異常を確認し、差異が残る場合は照合記録と `.pending` を保全します。

巻き戻し・削除・復旧時は、削除対象のフォルダーに正規タグだけが残る場合にそのタグを取り除けます。再生成が続いて停止した場合や一部だけ削除された場合は、退避先を残してください。削除は他の端末にも同期されることがあります。

**更新・削除が中断した場合**　MATLAB を閉じ、端末で同じ `update` または `uninstall` を再実行します。既定の場所を特定できない場合は `--dest` に元の絶対パスを明示します。復旧先を特定できる場合は生成環境を調べる前に中断記録を確認します。`--check` は状態の確認だけを行います。旧版を保持または復元した場合はそこで停止するので、内容を確認してから必要に応じて再実行します。一部だけ削除された場合は自動で削除を続けません。表示された退避先、照合記録、`.pending` を残し、個人ファイルを別の場所に保全します。新しく導入する場合は未使用の別の場所を指定してください。

更新前に他のセッションを閉じ、復旧用の previous と .pending は確認が済むまで保管します。

**再生成する前に**

再生成の前に作業を保存し、startup.m の自動設定を一時的に外して MATLAB を再起動する。既に設定済みのセッションでは make は停止する。復旧エラー時は表示された退避先を残し、MATLAB を終了してから旧版を戻す。

macOS では MATLAB が端末と異なる CMake を選ぶことがあります。次の出力を端末で確認した CMake の場所・版、Python の場所、GMP_ROOT と MPFR_ROOT の設定と照合します。

```matlab
system('command -v cmake && cmake --version && command -v python3')
getenv('GMP_ROOT')
getenv('MPFR_ROOT')
```

macOS では起動に使う端末で MATLAB_APP にインストール済みの .app の絶対パスを設定します。例えば `MATLAB_APP=` と入力し、Finder からアプリを端末へドラッグして Return を押します。

シェルが PATH を変更する場合は設定済みの端末から `SHELL=/bin/sh "$MATLAB_APP/bin/matlab" -nodesktop` で起動し直し、パスを再確認します。依存先を明示する場合は libis_build_check と make に同じ設定を渡します。

作成直前に MathWorks の公式情報で最新安定版を確認し、その MATLAB を使う。プレリリースは除く。CMake と C11 コンパイラ、同一 CPU・ABI の GMP と MPFR 開発用ファイルを用意する。macOS は対応する Xcode と CMake、Linux は開発パッケージ、Windows は対応する開発環境と DLL 検索パスを準備する。MATLAB から `system('cmake --version')` が成功することを確認する。依存先を自動検出できないときは MATLAB 起動前に GMP_ROOT と MPFR_ROOT を設定する。

```matlab
root = '/absolute/path/to/libis';
addpath(fullfile(root,'matlab','bin'))
addpath(fullfile(root,'matlab'))
stable = 'R2026b'; % 確認した最新安定版に変更
which make -all
% この版の matlab/make.m が先頭であることを確認
```

<a id="build-options"></a>

**設定を1つだけ選びます。** パスは実際の値に変更します。Homebrew なしの macOS では PATH、GMP_ROOT、MPFR_ROOT を設定した端末から MATLAB を起動し、Unix Makefiles を選びます。

標準の自動検出

```matlab
opt = struct();
```

macOS / Unix Makefiles

```matlab
prefix = fullfile(getenv('HOME'),'local');
opt = struct('Generator','Unix Makefiles','GMP_ROOT',prefix,'MPFR_ROOT',prefix);
```

Ninja

```matlab
opt = struct('Generator','Ninja','GMP_ROOT','/opt/gmp','MPFR_ROOT','/opt/mpfr');
```

Windows / Visual Studio + vcpkg

```matlab
opt = struct('Generator','Visual Studio 17 2022','CMAKE_TOOLCHAIN_FILE','C:/vcpkg/scripts/buildsystems/vcpkg.cmake','VCPKG_TARGET_TRIPLET','x64-windows');
```

Ninja では CMAKE_C_COMPILER も指定できる。make は生成前に libis_build_check(opt,api) で同じ設定を検査する。配布物では INPUTS.json と DELIVERY.json を保持する。追加設定値は日本語・英数字・半角空白・一般的なパス記号を使用する。

**事前検査（MEX は生成しません）**

MATLAB で、この版の matlab/make.m が先頭にあることを確認し、選んだ設定で検査します。`Build prerequisites OK` が表示されなければ、生成に進まず原因を解消します。

```matlab
libis_build_check(opt)
```

Ninja で事前検査だけを代わりに行う場合、シェルからはリポジトリ直下で `python3 -B cmake/distribution/master.py check --matlab --matlab-bin /path/to/matlab --cmake-arg=-GNinja` を使える。必要に応じて `--cmake-arg="-DGMP_ROOT=/path/to/gmp"` と MPFR_ROOT を追加する。Windows では python を使う。MEX 未同梱時は「Build prerequisites OK」と終了値 3 を確認して次に進む。2 は MATLAB 未検出または引数不備、1 は検査失敗。

生成器と依存先は opt に合わせます。端末での検査では MATLAB の root、stable、opt は設定されません。生成はこれらを設定した MATLAB に戻って行います。

**MEX の生成**

同じ MATLAB セッションで一度だけ実行し、`libis doctor OK` を確認します。

```matlab
make('R2018a',stable,opt)
```

生成後の build/mex-リリース名-拡張子-API/libis-local-build.json は手元の検証専用。生成時刻（UTC）、MATLAB 版・更新、CPU、API、C コンパイラ、GMP・MPFR の実行時バージョン、MEX とクラスの SHA-256 を記録する。契約情報と実ファイルのパスは記録しない。このファイルと build/ は提供物に含めない。

stable は生成直前に MathWorks の公式リリース情報で確認した値を使う。自動実行では環境変数 LIBIS_MATLAB_STABLE に設定できる。実行中の版との不一致・未指定・プレリリースなら停止する。毎回新しい作業先を用い、失敗時は旧 MEX を保持する。

macOS・Linux のローカル MEX では、make が CMake の選んだ共有ライブラリへのリンクを出力先の libis-deps に作る。依存先を移動・更新したときは MATLAB を再起動して作り直す。この出力は配布用に転用しない。

make は C ライブラリと MEX を構築し、このセッションで選択・診断する。C の方式 III だけでは MEX は生成されない。再起動後は root に前と同じ絶対パスを指定し、次の例でローカル MEX を有効にする。

```matlab
root = '/absolute/path/to/libis';
addpath(fullfile(root,'matlab','bin'))
libis_setup('local','R2018a')
libis_check
libis_doctor
```

`local` は build/mex-リリース名-拡張子-API の直下または Release を参照する。ソースを変更したら再ビルドする。別の MATLAB 版の出力を移して使わない。

### ソースから作成した実行環境のコピー（任意）

ローカル MEX を有効にした後、このコンピューターの**新しい**専用フォルダに実行用ファイルだけをコピーできます。再ビルド用のソース一式は残します。ソースの外にある既存の userpath が1つの場合は次を実行します。それ以外は destination に既存の親フォルダの下の新しい絶対パスを指定します。matlab/ だけのコピーでは動作しません。

```matlab
assert(~isempty(userpath) && isfolder(userpath))
destination = fullfile(userpath,'libis');
libis_install(destination)
```

userpath が空または複数の場合は代わりに次を使います。ソース外で書き込み可能な既存の親の下に、新しいフォルダを絶対パスで指定します。Windows の例は C:/work/libis-local です。

```matlab
destination = '/absolute/path/to/libis-local';
libis_install(destination)
```

JVM とローカル MEX が必要です。使用中の MEX、クラス、関数、照合情報、サンプル、試験、告知をコピーします。GMP・MPFR は導入したままにします。既存の場所への上書きや起動設定の変更は行いません。コピーは個人のローカル利用専用です。

旧版の設定を外して再起動し、root にコピー先を設定して同じ MATLAB 版と API でローカル MEX の初期化と診断を再実行します。

新しい MATLAB セッションでコピー先の直下（例 `libis/1.1.0/`）に移動し、同梱の `libis.m` で次を実行できます。userpath に libis.json がある場合はその選択が優先されます。未設定の番号付き配置では同じ親にある利用可能な最新版を選びます。任意名のコピー先ではそのコピーだけを使います。導入・再ビルドには元のソースを使います。旧形式のコピーにはソース側から `--overwrite` で一式を再配置してください。

```matlab
libis('start')
libis('status')
libis('stop')
```

`setup` で選択したコピーが自動起動するのは、利用者自身が startup.m に `libis('start')` を記入した場合だけです。

<!-- common section -->

低水準の手動確認だけを行う場合は、未起動のセッションで対象の matlab/bin にパスを通して次を実行します。

```matlab
    libis_setup('local','R2018a')
```

### 自分のスクリプトで確認する

master 一式の [自作例](../samples/matlab/project/README.ja.md) に独立したプロジェクトの例がある。

`libis OK` と使用中の MEX の絶対パスを確認したら、自分の .m ファイルに次を書いて実行する。順に 1（丸め誤差の範囲）と 5 が得られる。

```matlab
set_default_prec(128)
x = multi('0.25');
disp(sin(x).^2 + cos(x).^2)
disp(trace(multi([1 2;3 4])))
```

### 再起動・更新・復帰・削除

setup 後に自動起動したい場合は、自分の startup.m に次の1行だけを追加します。解除時はその行を削除します。


```matlab
libis('start')
```

利用を終えたら multi 変数を保存・破棄し、`libis_unsetup` で現在のセッションの登録を解除する。startup.m と保存済みパスは自動変更しない。別の版への切り替えは MATLAB を再起動してから行う。

<!-- local move -->

**手元の実行環境を移動・更新する場合**

1. 作業を保存し、個人のスクリプトをバックアップします。旧版の起動設定を外し、両方の導入先の外で MATLAB を再起動します。
2. 同じコンピューターでは元のローカル MEX を有効にし、新しい絶対パスで `libis_install(destination)` を実行します。環境や MATLAB リリースを変更した場合は先にソースから再ビルドします。
3. 再起動後に新しいルートを選び、`which multi_mex -all`、`libis_doctor`、上の計算を確認します。成功後にだけ起動設定を更新します。失敗時は旧ルートに戻して再起動します。
4. アンインストール時は追加した起動設定の範囲と保存済みの libis パスを外します。再起動して旧パスが消えたことを確認し、不要な実行用専用フォルダだけを削除します。userpath、無関係な起動処理、共有依存先、個人ファイルは残します。

<!-- end local move -->

### 読み込めないとき

|症状|対処|
|---|---|
|libis_setup が見つからない|root の直下に matlab/bin があるか確認し、addpath をやり直す。|
|libis:identity / libis:unusable|環境を確認し、同じ版の一式から導入し直してください。異なる版のファイルを混ぜないでください。|
|libis:missing|リリース名、mexext、配置先を確認する。未提供なら master 一式からビルドする。|
|libis:destination|ソース外の新しい絶対パスを指定します。書き込み可能な親だけを先に作り、リンクは避けます。<!-- local only -->|
|userpath が空または複数|destination を明示します。手動起動には使用するルートとその matlab/bin を指定します。<!-- local only -->|
|libis:local|対応するソースビルドを有効にします。実行用コピーはビルド元に使えません。<!-- local only -->|
|libis:shadow または違う版が選ばれる|which multi -all、which multi_mex -all、which libis_setup -all を確認し、古いパスや作業フォルダの同名ファイルを外して再起動する。|
|Invalid MEX-file|CPU、依存ライブラリ、Windows の DLL と PATH、コンパイラの互換性を確認する。別 ABI のファイルを混ぜない。|
|CMake の構成失敗|CMake、コンパイラ、GMP・MPFR、ソース一式と書き込み権限を確認する。異なる環境のキャッシュを流用しない。<!-- local only -->|

## 検証

```matlab
addpath('test/matlab')
test_multi_binaries
```

現在の MATLAB と CPU に対応する配布用 MEX があればそれらを、なければ build/ のローカル MEX を検査する。ゲートウェイ、数値レコード、メソッドの呼出し、追加演算、用例 8 本を確認する。

<a id="drive-start"></a>
## MATLAB Drive で登録済みの版を起動する

この例では、引数なしで起動する通常版は **1.1.0** です。開発版 **1.2.0-dev.1** を選んでも既定は変わりません。版ごとのフォルダは同じ階層に置きます。

```text
libis/
├── 1.1.0/
├── 1.1.0-dev.1/
└── 1.2.0-dev.1/
```

各端末で MEX を生成し、使用する版を登録してから実行します。共有フォルダが同期済みでも、端末ごとの承認ファイルが必要です。ここでは起動用ファイルをホーム直下の `.libis` に置いています。別の場所に登録した場合は `localDir` を変更してください。共有先や MEX のフォルダはパスに追加しません。

自動起動を無効にした新しい MATLAB セッションで、まず次を実行します。

```matlab
if ispc
    home = getenv('USERPROFILE');
else
    home = getenv('HOME');
end
localDir = fullfile(home,'.libis');
addpath(localDir,'-begin')
```

端末の起動用フォルダ（LocalDir）をパスに追加した後、MATLAB で次のうち必要な行を実行します。通常版と開発版の起動はどちらか一つを選びます。

- `libis('start')` — 利用可能な最新の登録版を起動
- `libis('start','1.2.0-dev.1')` — 登録した開発版を今回だけ使用
- `libis('status')` — 現在の状態を確認
- `libis('stop')` — multi 変数を保存・消去してから解除

ソース直下でも登録先が優先されます。登録がない場合はローカルビルドを使います。明示選択にはソース直下で `libis('start',destination)` に絶対パスを渡します。別プロセスでの診断はソース直下で `libis('status','auto')` を実行します。

**通常の起動**　次の表から1つだけ実行します。

| 使用する版 | コマンド |
|---|---|
| 1.1.0 | `libis('start','1.1.0')` |
| 1.1.0-dev.1 | `libis('start','1.1.0-dev.1')` |
| 1.2.0-dev.1 | `libis('start','1.2.0-dev.1')` |

**自動起動**　端末の起動用フォルダを追加して `libis('start')` を実行します。手動と同じ順序で承認済みの版を調べます。s.nextVersion は照合前の候補です。実際の選択は s.version で確認します。

**確認と復旧**　`s=libis('status')` の s.version が利用中の版、s.defaultVersion が既定、s.buildId が生成 ID です。共有先の同期状態は検査しません。conflict の場合は `which libis -all` と `which multi_mex -all` を確認します。cleanupPending の場合は作業を保存して再起動します。旧設定は `libis('start','Profile',file)` で明示し、必要に応じて Work、Target、API を指定します。移行前に LocalDir を退避し、競合時は新しい LocalDir に導入します。復旧時は MATLAB を終了し、以前の一式に戻します。

**通常版に戻す**　直接起動を設定した場合はその呼び出しを外し、MATLAB を再起動します。パス設定後に `libis('start')` を呼びます。どちらの方式でも `libis_doctor` で動作を確認できます。

引数 `Work` は開発版の番号を指定します。中間フォルダ `work/` は不要です。登録済みの版を使うだけなら `install_libis`、`update_libis`、`promote_libis` は実行しません。特に `promote_libis` は通常版の内容を変更します。

## 同一利用者の端末間で共有する場合

旧形式（形式1）の手順です。番号付きの版は[こちら](#drive-start)から起動してください。

クラウド上の専用フォルダの下で、同じ世代のMファイルを共有し、MATLABリリース・MEX拡張子・ライブラリ構成・API別にMEXを追加できます。端末ごとに同じ版の完全なソースから通常の make または accept_gateway で生成し、対象を有効化してから、ソース直下で次の例を実行します。第4引数は使用した構成に合わせます。Windowsの例は msvc です。各端末には実行時にも同じGMP・MPFRが必要です。

```matlab
addpath(fullfile(pwd,'setup'))
root = fullfile(matlabdrive,'libis','trial','matlab');
if ~isfolder(root), mkdir(root); end
pin = libis_shared('publish',root,'v1','appleclang','R2018a');
libis_unsetup
profileFile = fullfile(prefdir,'libis-v1.mat');
libis_shared('profile',root,pin,profileFile);
libis_shared('status',profileFile)
libis_shared('start',profileFile);
libis_check
libis_shared('stop')
```

最初の端末で共通部を作り、他の端末では versions/v1/COMMON_READY と全ファイルの同期を待ってから実行します。各区画は1台が担当します。更新時は別の世代名と新規の設定ファイルを使います。同じ名前への上書きはできません。同期中のエラーは全件取得してから再確認してください。競合時は既存の世代を保存し、新世代を作成してください。

次回からは端末内の信頼できる setup/ を addpath し、libis_shared('start',fullfile(prefdir,'libis-v1.mat')) を呼びます。必要ならこの2行だけを端末固有の startup.m に記述します。設定ファイルにはローカル絶対パスと承認済みのハッシュが入るため共有しません。共有先を genpath しないでください。実行時は対象だけを検査して端末の一時領域で使います。終了前に multi 変数を消去し、libis_shared('stop') で解除します。異なるクラス版へ移る場合はMATLABを再起動してください。自動起動、同期設定、旧世代の削除は行いません。

環境によってはバッチ起動で `matlabdrive` が使えません。その場合は同期済みフォルダの絶対パスを root に直接指定します。保存後は設定ファイル内の絶対パスを使います。

## 固定配置の導入と復旧（形式2）

上記 versions/<世代> は旧形式。新形式は選択した root の 1.1.0/ 直下に @multi、bin、samples、test を置き、開発版は同じ root 直下の 1.2.0-dev.1/ に分ける。ソース、起動設定、退避先はそれぞれ同期先の外に置く。各端末で同一版の完全なソースを用意し、まず本書のビルド前提を確認する。外部へのMEX配布は行わない。

1. 自動設定のない新規セッションでソース直下から addpath('setup')。install_libis は標準候補、MATLAB Drive、任意の親、既存の導入先から選ぶ。親の選択時だけ libis を補う。直接指定では末尾まで指定し、空の導入先を使う。対話時の最終確認で取り消せる。
2. 以下は新規用。src、root、localDir は互いに独立した絶対パスを指定する。localDir は端末内の専用ディレクトリ。変更前に plan の出力を確認する。apply は実際に書き込む。既に試験した静的版の有効なゲートウェイを使う場合だけ UseActive を true にし、Target と API を実体に合わせる。通常は make で新規生成する。

```matlab
opt = {'LocalDir',localDir,'Source',src,'Work','1.2.0-dev.1'};
plan = install_libis(root,opt{:},'Action','plan')
q = install_libis(root,opt{:},'Action','apply');
state = libis('start','Work','1.2.0-dev.1','Profile',q.profile);
libis_doctor
libis_shared('stop')
```

3. pending は未昇格。複数環境での初回導入では Required に必要な区画のキーを指定する。手動コピーでは作業版全体を運び、クラウドでは完全同期を待つ。担当端末を1台ずつ切り替え、update_libis('Root',root,opt{:},'Expected',h,'Action','apply') で既存作業版へ区画を追加する。h は別途照合した現在の作業版 READY。ソースや変更番号が異なる場合は別名で作る。再生成は install_libis の Mode を rebuild とし Expected を指定する。二重登録や同期衝突を検出したら変更を止める。
4. 全区画の試験後に、同期先以外に承認JSONを用意する。releaseHash は候補の READY、approved は確認者の論理値、results は各区画の key（例 bin/R2026b/mexmaca64/appleclang/R2018a）、record（区画の READY）、stages（実際に合格した段階番号の配列）を持つ。全区画で1から17まで順に必要。承認は試験の代用にならない。代表端末の作業版設定も最終ハッシュに対応していることを確認する。
5. 代表端末だけが下記を実行する。初回は backup が空。既存版の場合は p.backup を復旧用に控える。別端末では信頼できる自端末の設定を用意し、通常版を Mode='attach' と Profile で登録する。移行元が旧形式なら空の別の root で Mode='migrate' と旧 Profile を使う。設定ファイルを他人や別OSからコピーしない。

```matlab
p = promote_libis('1.2.0-dev.1','Root',root,'LocalDir',localDir, ...
    'Expected',q.releaseHash,'Evidence',reportFile,'Action','apply');
libis('start','Profile',p.profile);
libis_doctor
libis_shared('stop')
```

端末の起動用フォルダだけを addpath(localDir,'-begin') し、通常は libis('start') を呼ぶ。直接起動は libis('start','Profile',p.profile)。起動時の設定変更は明示した StartupFile に限る。Startup の none は無変更、manual はパスだけ、auto は libis('start')、direct は auto と同じ最新版選択を行う。共有先には genpath を使わない。旧プロジェクトでは libis('start',root,true) がローカルビルド、false がパッケージを選ぶ。

復旧は rollback_libis('Root',root,'LocalDir',localDir,'Backup',id,'Action','apply')。既定は自端末の退避コピー。共有版の復元には Scope を shared とし、Expected に現在の通常版のハッシュを指定する。昇格中断で recovery.mat が残った場合は、記載された旧版と現物を照合してから復旧する。解除は新規セッションで uninstall_libis('LocalDir',localDir,'Action','apply')。通常版・作業版・退避先は保存される。

<!-- instructions end -->



[BUILD](BUILD.ja.md) · [DISTRIBUTION](DISTRIBUTION.ja.md) · [INSTALL](INSTALL.ja.md)
