# GrADSDatasets.jl

[YAXArrays.jl](https://github.com/JuliaDataCubes/YAXArrays.jl) で GrADS 形式（`.ctl` 記述ファイル + フラットバイナリ）の格子データを読むための、読み込み専用バックエンドです。

GrADS 2.3 のソース（`gaddes.c` / `gaio.c` / `gautil.c` / `gaexpr.c`）の処理をそのまま移植しています。テストでは、合成データ 31 ケースについて GrADS 2.3 本体が表示する値と一致することを確認しています。

[![CI](https://github.com/hiroki-mac/GrADSDatasets.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/hiroki-mac/GrADSDatasets.jl/actions/workflows/CI.yml)

## インストール

```julia
using Pkg
Pkg.add(url = "https://github.com/hiroki-mac/GrADSDatasets.jl")
```

手元で開発する場合は `Pkg.develop(path = "/path/to/GrADSDatasets")` を使います。

## 使い方

```julia
using YAXArrays, GrADSDatasets

ds = open_dataset("T.ctl")          # 拡張子 .ctl なら自動でこのバックエンドが選ばれる
T  = ds.T                           # YAXArray (lon, lat, lev, time)
T[lon = Near(140), lat = Near(35)]  # 遅延読み込み

# オプションを渡すときは GrADSDataset を直接作る
ds = open_dataset(GrADSDataset("wrf.ctl"; pdef = :native))
```

### 次元と座標

| GrADS | YAXArrays の次元 | 備考 |
|---|---|---|
| XDEF | `lon` | `@ lon ...` 属性を反映 |
| YDEF | `lat` | LINEAR / LEVELS / GAUST62 / GAUSR15–40 / MOM32 |
| ZDEF | `lev` | 層数が ZDEF より少ない変数は `lev_<n>`（ZDEF の先頭 n 層）。`levs = 0` の変数は鉛直次元なし |
| TDEF | `time` | `minutes since 開始時刻`。暦は `proleptic_gregorian`、`365_day_calendar` なら `noleap` |
| EDEF | `ens` | アンサンブル名。EDEF がなければ次元なし |

- 未定義値（UNDEF の ±1e-5 相対範囲、NaN、Inf。GrADS と同じ判定）は `missing` になります。
- 要素型は、通常の 4 バイト実数が `Union{Missing,Float32}` です。`-1,40,…` の整数データはその型のまま（`UInt8` / `UInt16` / `Int16` / `Int32`）返します。PDEF を緯度経度格子に補間した値は `Float64` です。
- 変数名は ctl に書かれた表記のままです（`q=>hum` のような別名があれば別名を使います）。
- `@` 属性行はそれぞれ変数・座標・global の属性に入ります。説明文は `long_name` になります。

## 対応している記述ファイルの項目

- **DSET**: `^`（ctl からの相対パス）と `$ENV` に対応
- **OPTIONS**: `template`, `sequential`, `yrev`, `zrev`, `big_endian`, `little_endian`, `byteswapped`, `365_day_calendar`
- **ヘッダ類**: `FILEHEADER`, `THEADER`/`HEADERBYTES`, `TRAILERBYTES`, `XYHEADER`, `XYTRAILER`, `TOFF`
- **テンプレート**: `%y2 %y4 %m1 %m2 %mc %mh %mH %d1 %d2 %h1 %h2 %h3 %n2 %j3 %x1 %x3`、`%t1–%t6 %tm1–%tm6`、予報時間 `%f2 %f3 %fn2 %fhn %fdhn`、初期時刻 `%i…`、`%ch`（`CHSUB`、`*` による終端省略、CHSUB 文字列内のテンプレート）、`%e`。ファイルが存在しない時刻は GrADS と同じく未定義値になります。
- **EDEF**: `NAMES` 形式と、メンバーごとに長さ・初期時刻を持つ拡張形式。`%e` テンプレートと単一ファイルの両方
- **VARS の units 欄**: `99`、`-1,20`（VAR と T の入れ替え）、`-1,40,1`、`-1,40,2`、`-1,40,2,-1`、`-1,40,4`
- **PDEF**: `nps`, `sps`, `lcc`, `lccr`, `eta.u`, `pse`, `ops`, `rotll`, `rotllr`, `bilin`, `file`, `general`（stream/sequential、binary/binary-big/binary-little）
  - 既定の `pdef = :latlon` では、GrADS と同じ方法で XDEF/YDEF の緯度経度格子に補間します（双一次補間、または pdef ファイルの重み）。風ベクトルの回転は `VECTORPAIRS`、または units 欄の `33`/`34` で指定された組に適用されます。
  - `pdef = :native` では元の格子のまま（次元 `x`, `y`）返します。

## GrADS と意図的に違う点

- **月単位 TDEF で 29〜31 日始まりの場合**: GrADS は表示時に、たとえば `31jan + 1mo`（GrADS の暦計算では 3 月 3 日）を時刻に直してから格子番号に戻すため、`t=2` に 3 番目のレコードを表示します。このパッケージは `t` 番目のレコードをそのまま返します。時刻ラベルは GrADS と同じです。
- **PDEF と `yrev`/`zrev`/`XYHEADER` の併用**: GrADS は PDEF の読み込み時にこれらを無視します。このパッケージはドキュメントどおりに適用します。
- **回転した風の値**: GrADS は表示時に単精度へ丸めるようで、値の大きさに対して 1e-7 程度の差が出ます。このパッケージは倍精度で計算します。

## 対応していないもの

- `DTYPE`（netcdf, grib, station など）。読めるのはフラットバイナリの格子データだけです。
- `cray_32bit_ieee`、PDEF の `packed` バイト順
- units の `-1,10` と `-1,30`（GrADS 2.x も無視します。警告を出して標準の並びで読みます）
- `pdef = :native` での 2 次元緯度経度座標。GrADS の PDEF は緯度経度から格子番号への変換しか持たないためです。

## テスト

```julia
Pkg.test("GrADSDatasets")
```

`test/cases.jl` の 31 ケース（各種レイアウト、整数型、テンプレート、アンサンブル、暦、ガウス格子、すべての PDEF 種別）について、データファイルをテスト時に生成し、`test/reference/` に保存した GrADS 2.3 の出力と比べます。参照値を作り直すときは、GrADS が入った環境で次を実行します。

```sh
GRADS=/path/to/grads julia --project test/make_reference.jl
```
