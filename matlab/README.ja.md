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

**端末で実行する場合**

ソース直下で目的に合う1行だけを選びます。表の各行は独立した例です。R2026b は生成直前に確認した最新安定版に変更します。MSYS2 は実験用です。

**macos-brew**

|操作|コマンド|
|---|---|
|setup|`./setup/macos-brew.sh setup --release R2026b --gui`|
|build|`./setup/macos-brew.sh build --release R2026b --batch`|
|start|`./setup/macos-brew.sh start --gui`|
|enable|`./setup/macos-brew.sh enable`|
|copy|`./setup/macos-brew.sh copy`|
|install|`./setup/macos-brew.sh install`|
|update|`./setup/macos-brew.sh update --release R2026b --gui`|
|disable|`./setup/macos-brew.sh disable`|
|uninstall|`./setup/macos-brew.sh uninstall`|
|status|`./setup/macos-brew.sh status`|

**macos**

|操作|コマンド|
|---|---|
|setup|`./setup/macos.sh setup --release R2026b --gui`|
|build|`./setup/macos.sh build --release R2026b --batch`|
|start|`./setup/macos.sh start --gui`|
|enable|`./setup/macos.sh enable`|
|copy|`./setup/macos.sh copy`|
|install|`./setup/macos.sh install`|
|update|`./setup/macos.sh update --release R2026b --gui`|
|disable|`./setup/macos.sh disable`|
|uninstall|`./setup/macos.sh uninstall`|
|status|`./setup/macos.sh status`|

**linux**

|操作|コマンド|
|---|---|
|setup|`./setup/linux.sh setup --release R2026b --gui`|
|build|`./setup/linux.sh build --release R2026b --batch`|
|start|`./setup/linux.sh start --gui`|
|enable|`./setup/linux.sh enable`|
|copy|`./setup/linux.sh copy`|
|install|`./setup/linux.sh install`|
|update|`./setup/linux.sh update --release R2026b --gui`|
|disable|`./setup/linux.sh disable`|
|uninstall|`./setup/linux.sh uninstall`|
|status|`./setup/linux.sh status`|

**windows-ucrt64**

|操作|コマンド|
|---|---|
|setup|`./setup/windows-ucrt64.sh setup --release R2026b --gui`|
|build|`./setup/windows-ucrt64.sh build --release R2026b --batch`|
|start|`./setup/windows-ucrt64.sh start --gui`|
|enable|`./setup/windows-ucrt64.sh enable`|
|copy|`./setup/windows-ucrt64.sh copy`|
|install|`./setup/windows-ucrt64.sh install`|
|update|`./setup/windows-ucrt64.sh update --release R2026b --gui`|
|disable|`./setup/windows-ucrt64.sh disable`|
|uninstall|`./setup/windows-ucrt64.sh uninstall`|
|status|`./setup/windows-ucrt64.sh status`|

**windows-clang64**

|操作|コマンド|
|---|---|
|setup|`./setup/windows-clang64.sh setup --release R2026b --gui`|
|build|`./setup/windows-clang64.sh build --release R2026b --batch`|
|start|`./setup/windows-clang64.sh start --gui`|
|enable|`./setup/windows-clang64.sh enable`|
|copy|`./setup/windows-clang64.sh copy`|
|install|`./setup/windows-clang64.sh install`|
|update|`./setup/windows-clang64.sh update --release R2026b --gui`|
|disable|`./setup/windows-clang64.sh disable`|
|uninstall|`./setup/windows-clang64.sh uninstall`|
|status|`./setup/windows-clang64.sh status`|

**windows-msvc**

|操作|コマンド|
|---|---|
|setup|`.\setup\windows-msvc.ps1 setup --release R2026b --gui`|
|build|`.\setup\windows-msvc.ps1 build --release R2026b --batch`|
|start|`.\setup\windows-msvc.ps1 start --gui`|
|enable|`.\setup\windows-msvc.ps1 enable`|
|copy|`.\setup\windows-msvc.ps1 copy`|
|install|`.\setup\windows-msvc.ps1 install`|
|update|`.\setup\windows-msvc.ps1 update --release R2026b --gui`|
|disable|`.\setup\windows-msvc.ps1 disable`|
|uninstall|`.\setup\windows-msvc.ps1 uninstall`|
|status|`.\setup\windows-msvc.ps1 status`|

<a id="compatibility"></a>

**旧コマンドからの移行と名前の競合**

ソース直下で `libis('help')` を実行すると操作一覧を表示します。旧スクリプトの `libis_start` は `libis('start')`、`libis_install_user` と `libis_setup_user` はそれぞれ `libis('install',...)` と `libis('setup',...)` に変更します。他の操作も `libis_` を除いた操作名を先頭に置き、後続の引数の順序を維持します。

旧10コマンドを使う場合だけ、ソース直下で `addpath(fullfile(pwd,'setup','compat'))` を実行し、ソース直下を現在のフォルダにしたまま旧スクリプトを実行します。不要になったら `rmpath(fullfile(pwd,'setup','compat'))` で解除します。内部関数 `libis_command` は廃止しました。

旧関数の `libis_copy`、`libis_enable`、`libis_install_user`、`libis_uninstall`、`libis_setup_user`、`libis_update` では、末尾のコピー先に `''` または `""` を指定すると省略扱いになります。新しい `libis` では空文字列を渡さず、引数自体を省略します。例えば `libis_copy('macos-brew','')` は `libis('copy','macos-brew')` に相当します。

`which libis -all` と `whos libis` で同名関数や変数を確認します。変数は必要に応じて別名で保存し、使用するソース直下の `libis.m` が選ばれていることを確認します。

**ソース直下からの自動化**

[環境別コマンド](../README.ja.md#automatic-matlab)の代わりに、MATLAB の現在のフォルダをソース直下にして次から1行を選べます。macos-brew は表の環境名、R2026b は生成直前に確認した最新安定版に変更します。`libis('start')` は現在のセッションで実行します。他は Python 経由で同じ MATLAB の別プロセスを起動できる環境が必要です。生成、統合導入、更新、削除の前には自動設定を解除し、作業を保存して再起動します。

```matlab
libis('build','macos-brew','R2026b')
libis('start')
libis('enable','macos-brew')
libis('copy','macos-brew')
libis('install','macos-brew')
libis('setup','macos-brew','R2026b')
libis('update','macos-brew','R2026b')
libis('status','macos-brew')
libis('disable','macos-brew')
libis('uninstall','macos-brew')
```

|MATLAB 操作（引数は省略）|処理と現在のセッションへの影響|
|---|---|
|`build`|別プロセスで生成し、現在のセッションでも読み込む|
|`start`|現在のセッションだけで読み込む|
|`enable`|次回の起動先を登録する|
|`copy`|実行用コピーを作成する|
|`install`|コピーを作成して次回の起動先に登録する|
|`setup`|生成・コピー・登録を行う|
|`update`|既存コピーを更新し、登録済みなら独立した起動で検査する|
|`status`|新しく起動した別プロセスの状態を表示する|
|`disable`|次回以降の自動起動を解除する|
|`uninstall`|解除済みのコピーを削除する|

現在の MATLAB で読み込んだ場所は `which multi_mex -all`、動作は `libis_check` で確認します。登録・解除は現在のセッションの検索パスを変更しません。

コピー先を変えるときは copy、install、setup、update、enable、start、uninstall の対応する関数の末尾に絶対パスを追加します。

- macos-brew と linux は Ninja、macos は Unix Makefiles と既定の $HOME/local を使います。必要に応じて GMP_ROOT と MPFR_ROOT を設定します。MSVC は Visual Studio 2022 と VCPKG_ROOT、MSYS2 は対応シェルと Ninja を用います。各環境の端末から MATLAB を起動して設定を引き継ぎます。
- 自動設定にはホーム配下でソース外の個人用 userpath が1つ必要です。手動の設定や複数の startup.m は先に整理します。既存の UTF-8 ファイルを変更する前に同じ場所に startup-*.bak を保存します。再起動検査に失敗すると元に戻します。競合時はバックアップと現状を比較し、自分の変更を残して復元します。設定できない場合は明示した新規のコピー先と `libis('start',destination)` を使います。
- ログは ~/.libis/logs、コピーの照合記録は ~/.libis に保存します。削除は自動化で作成した未変更のコピーだけが対象です。他のセッションを閉じ、解除後に実行します。自動起動を確認できない場合は手順7.9.4で実際の検索先を確認します。GUI とコンソールの初期化通知を最大120秒待ちます。時間超過時は開いたウィンドウを確認し、重複起動を避けます。

`libis('start')` と `libis('build',...)` の有効化処理では、今回一時的に追加した `setup/` を終了時に検索パスから外します。計算用のパスは残ります。既に検索パスにある `setup/` と、利用者が追加した `setup/compat/` は維持します。有効化に失敗した場合は、開始前の検索パスと有効化情報を復元します。別の版に切り替える前に、現在の版で `libis_unsetup` を実行します。旧版の互換用パスを追加していた場合は、そのパスも手動で外してください。

**移行と復元**

環境を一意に判定できる場合は `libis('status')`、`libis('build','R2026b')` のように環境名を省略できます。コピー先を指定する場合は環境名も指定します。ただし `libis('start',destination)` は操作名の後にコピー先の絶対パスだけを受け取ります。次の例は macos-brew 用です。ソース外の既存の親フォルダを選び、各行を必要なときだけ使います。

```sh
./setup/macos-brew.sh install --dest "$HOME/libis-local"
./setup/macos-brew.sh status
./setup/macos-brew.sh update --release R2026b --dest "$HOME/libis-local"
./setup/macos-brew.sh disable
./setup/macos-brew.sh uninstall --dest "$HOME/libis-local"
```

<a id="update-session"></a>

**MATLAB 内から登録済みのコピーを更新する場合**

以下は macos-brew の例です。コピー先に合う方を選び、ソース直下で1行目だけを実行します。作業を保存して MATLAB を終了し、自動起動なしで再起動します。ソース直下で2行目を実行し、成功した場合だけ3行目で再登録します。再起動後に `libis_check` で確認します。

**既定のコピー先**

```matlab
libis('disable','macos-brew')
libis('update','macos-brew','R2026b')
libis('enable','macos-brew',fullfile(userpath,'libis'))
```

**独自のコピー先**　再起動後に `destination` に更新対象の絶対パスを設定します。2行目の `update` の第4引数と3行目の `enable` の第3引数には、同じ `destination` を指定します。

```matlab
libis('disable','macos-brew')
libis('update','macos-brew','R2026b',destination)
libis('enable','macos-brew',destination)
```

特殊な ACL などを保持できないときは自動編集を中止します。手順7.9.4の手動設定を使います。更新の中断後は同じ update 操作を再実行します。新旧の内容と照合記録が一致する場合だけ完了を確認するか旧版を復元します。旧版に戻った場合は状態を確認してから再度更新します。判定不能な場合は退避先と .pending を残し、以下の復元手順を確認します。

<a id="input-checks"></a>

**MATLAB 起動前の入力検査**

端末の `setup`、`build`、`update`、`copy`、`install` は、`--check` を付けた場合も MATLAB の起動前に実行用と開発用の照合一覧を検査します。`--dry-run` は引数の確認だけです。中断した更新のオフライン復旧は入力検査より先に行います。

入力検査で停止したら、表示されたファイル名と一覧名を確認します。利用者が追加した試験はソースの外に保管し、配布ファイルの不足や変更があれば同じ版の信頼できるソース一式を復元します。照合一覧を手動で書き換えたり、中断記録を削除したりせず、元のコマンドを再実行します。ソース直下で入力だけを再検査するには `python3 -B cmake/distribution/master.py verify --build-inputs` を実行します。Windows では `python3` を `python` に置き換えます。

<a id="initial-recovery"></a>

**初回導入の中断からの復旧**

1. 前の処理と MATLAB を終了します。元のソース、MATLAB の版・CPU、コピー先を変えず、端末で同じ `copy`、`install` または `setup` を再実行します。`--release` と `--dest` も元の指定を使います。`--check` は再開しません。
2. 照合済みならコピーを再利用します。`copy` は読み込みを再検査し、`install` と `setup` は起動設定を確認して別プロセスで検査します。生成中に止まった `setup` は再生成する場合があります。最終検査後に `.pending` が消えます。
3. 照合前のコピーが残った場合や、コピー・照合記録・startup.m が変更された場合は停止します。既存の内容、`~/.libis` の記録、表示された `startup-*.bak` を保管してください。差分を確認し、個人の変更を残します。照合できないコピーは上書きせず、新しい場所を `--dest` で指定します。

登録前は変更前の startup.m、登録完了後は変更後の内容と一致する場合だけ再開します。書き込み中に限り、どちらの状態からも再開できます。登録完了後にバックアップを戻した場合や自動作成されたファイルを削除した場合は、再登録せずに停止します。

中断した `install` または `setup` の再開時に起動検査が失敗し、プログラムが startup.m を自動復元した場合は、ログで原因を確認して解消後、同じコマンドを再実行できます。登録前に startup.m が存在しなかった場合は、自動作成した startup.m を削除します。復元中に処理が止まった場合も、同じコマンドで再開します。登録前または登録後の状態と一致すれば、照合済みのコピーを再利用して起動を再検査します。

中断記録の必須項目が欠けている場合や、操作・処理段階・版・CPU・パス・照合情報が一致しない場合は復旧を停止します。登録時に退避した `startup-*.bak` が見つからない場合や内容が変わった場合も同様です。記録を削除・書き換えず、元の指定と退避ファイルを確認します。照合できない場合は別の新しい場所を使います。

**更新・削除が中断した場合**　MATLAB を閉じ、端末で同じ `update` または `uninstall` を再実行します。既定の場所を特定できない場合は `--dest` に元の絶対パスを明示します。復旧先を特定できる場合は生成環境を調べる前に中断記録を確認します。`--check` は状態の確認だけを行います。旧版を保持または復元した場合はそこで停止するので、内容を確認してから必要に応じて再実行します。一部だけ削除された場合は自動で削除を続けません。表示された退避先、照合記録、`.pending` を残し、個人ファイルを別の場所に保全します。新しく導入する場合は未使用の別の場所を指定してください。

1. 手動設定からの移行前に startup.m を複製し、手動で追記した libis の区間だけを外して再起動します。登録後の status で active と setup、gateway の場所を確認します。別の MATLAB で開き直した場合は `libis_check` も実行します。
2. 更新前には他のセッションを閉じます。更新は起動設定を変えません。切替検査で失敗すると旧版を戻します。成功時も表示された退避先の previous は確認が済むまで保持します。強制終了時は退避先と導入先、~/.libis の .pending を照合し、手動で上書きしないでください。照合票と内容が一致するまで上書きせず、新しい場所への導入も検討します。
3. 起動設定の復元時は MATLAB を閉じ、現状を別名で保存してから表示された startup-*.bak の内容を startup.m に戻します。追加した設定は差分を確認して反映します。削除失敗時は表示された退避先に残るファイルを保管します。削除成功後もソース、ログ、バックアップ、更新時の退避先は残ります。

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

<!-- common section -->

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

最初に `userpath` と `which startup -all` を確認し、個人用ファイルだけを編集します。使用する版の設定を1つだけ残し、再生成前は外します。libis の外で再起動して `which multi_mex -all` と `libis_doctor` を確認します。

- 毎回手動で設定するか、自分の startup.m に以下を一度だけ記入する。既に設定があればその箇所を更新する。既存内容は残す。手動設定で確認した導入先と同じ引数で libis_setup を呼び出します。genpath や複数版の一括登録は避ける。
- 更新は別フォルダに展開し、新規セッションでパスと計算結果を確認してから startup.m の参照先を変更する。戻すときは旧フォルダを再指定して再起動する。
- 削除時は追記した設定だけを外し、保存済みのパスがあれば MATLAB のパス設定から対象だけを除く。再起動して `which multi_mex -all` で参照が消えたことを確認する。自作コードを退避し、不要な専用フォルダだけを削除する。

```matlab
libisRoot = '/absolute/path/to/libis';
libisBin = fullfile(libisRoot,'matlab','bin');
if isappdata(0,'libisActiveGateway')
    active = getappdata(0,'libisActiveGateway');
    assert(strcmp(active.base,libisBin),'Detach the other version with libis_unsetup')
    libis_check
    clear active
else
    addpath(libisBin)
    libis_setup('local','R2018a')
end
clear libisRoot libisBin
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

<!-- instructions end -->



[BUILD](BUILD.ja.md) · [DISTRIBUTION](DISTRIBUTION.ja.md) · [INSTALL](INSTALL.ja.md)
