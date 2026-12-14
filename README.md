# Drop1.jl

**必要な Julia バージョン:** 1.12 以降

**Drop1** は、1 を含む多重ダイアモンドゼータの添字を、1 を含まない添字の整数係数線形結合へ展開する Julia ライブラリです。

## インストール

Drop1 は General レジストリには未登録の開発版です。Julia 1.12 以降で利用できます。

### 別のプロジェクトから利用する

```julia
using Pkg
Pkg.add(url="https://github.com/YuttariKanata/Drop1")
```

Drop1 の `Project.toml` に `InPlace.jl` の取得元も指定してあるため、URL から追加すると未登録依存パッケージも解決されます。

### リポジトリを clone して開発する

リポジトリのルートで Julia を起動します。

```powershell
julia --project=.
```

その後、REPL で依存関係を準備します。

```julia
using Pkg
Pkg.instantiate()
```

## 使い方

```julia
using Drop1

result = drop1((1, 3))
show_drop1(result)
```

c 表現から直接計算する場合：

```julia
result = drop1_from_c((2, 2))
```

結果は `Dict{Tuple,BigInt}` です。キーが展開後の添字、値がその整数係数です。計算結果は全項保持され、`show_drop1` の `limit` は表示件数だけを制限します。

```julia
show_drop1(result; limit=20)
coefficient = get(result, (2, 2), big(0))

# 全展開を構築せず、1 項の係数だけを計算
drop1_coefficient((1, 3), (4,))    # 1
drop1_coefficient((1, 3), (2, 2))  # -1
```

`drop1_coefficient` と `drop1_coefficient_from_c` は、指定した添字の
係数だけを求めます。全展開の `Dict` は作らず、結果は `BigInt` です。
`term` の各成分は 2 以上である必要があります。入力と重さが異なる場合は 0 を返します。

## オプション

```julia
result, stats = drop1((1, 3, 1, 3); with_stats=true)

drop1(index; solver_backend=:reverse_trie) # 既定の高速経路
drop1(index; solver_backend=:dict)         # 独立した参照ソルバー
drop1(index; coefficient_backend=:auto)   # Int128、必要ならBigIntへ再計算
drop1(index; coefficient_backend=:bigint) # 常にBigInt
```

`solver_backend` は `:reverse_trie` または `:dict`、`determinize_backend` は `:spa` または `:dict` を指定できます。`coefficient_backend=:auto` は Int128 で計算し、オーバーフローした場合は BigInt で最初から再計算します。どの経路でも返す係数型は BigInt です。

## テスト

```julia
using Pkg
Pkg.test()
```

大規模な完全一致検証と深い入力の回帰テストは通常テストから分離しています。必要な場合は `Pkg.test(test_args=["--slow"])` で実行できます。

## 開発用ベンチマーク

`benchmark/Project.toml` の環境で BenchmarkTools を使います。初回のみ、リポジトリのルートから次を実行します。

```julia
using Pkg
Pkg.activate("benchmark")
Pkg.develop(path=".")
Pkg.instantiate()
```

その後、同じ環境で `benchmark/benchmark_int128_mul.jl` や `benchmark/benchmark_reverse_trie_phases.jl` を実行してください。

## 多重ダイアモンドゼータスター値（実験的）

スター値の Drop1 展開は `drop1_star` で計算できます。

```julia
result = drop1_star((3, 1, 2))
show_drop1(result)
```

`drop1_star` は、入力側の縮約を run-length DAG としてまとめ、通常版 Drop1 の再帰状態を共有します。出力側の符号付き縮約も weighted determinization の段階で処理します。

正しさの検証用に、縮約を列挙する低速な参照実装もあります。

```julia
reference = drop1_star_reference((3, 1, 2))
@assert result == reference
```

`drop1_star_reference` は小さな入力での検証用です。実験的な中間 API として、入力側のスター変換を行わず、出力側の符号付き縮約だけを適用する `drop1_star_output_from_c(c)` も用意しています。

スター版は現在研究開発中です。通常版と同等の速度はまだ達成・保証されておらず、実装・API は今後変更される可能性があります。
スター版の速度比較には、ベンチマーク環境で次を実行します。

```julia
include("benchmark/benchmark_star.jl")
```

通常版・高速スター版・低速 Reference を同じ入力で比較し、スター版と通常版の比率も表示します。Reference は縮約数に応じて急増するため、小さな入力でのみ実行してください。