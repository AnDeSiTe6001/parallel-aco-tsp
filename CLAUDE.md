# Parallel ACO TSP Solver — 專案說明

## 專案概述

用 C++17 + OpenMP 實作三種蟻群演算法（ACO）變體解 TSP，並支援 Island Model 平行化。
使用 TSPLIB 標準測試集作為 benchmark，輸出 best tour length、執行時間、gap(%)。

---

## 檔案結構

```
final/
├── CLAUDE.md              ← 本文件
├── Record.md              ← 實驗數據紀錄
├── Makefile
├── main.cpp               ← CLI 入口、參數解析、結果輸出
├── tsplib.h               ← TSPLIB 解析器（EUC_2D / GEO / ATT）
├── aco_solver.h           ← 抽象基底類別（ACOConfig、共用 roulette 建構）
├── ant_system.h           ← AS（Ant System）實作
├── ant_colony_system.h    ← ACS（Ant Colony System）實作
├── mmas.h                 ← MMAS（Max-Min Ant System）實作
├── island_model.h         ← Island Model（OpenMP 平行 + Ring Migration）
├── run_experiments.sh     ← 批次實驗腳本
└── data/                  ← TSPLIB .tsp 測試檔案
    ├── eil51.tsp
    ├── berlin52.tsp
    ├── st70.tsp
    ├── eil76.tsp
    ├── rat99.tsp
    ├── kroA100.tsp
    ├── ch150.tsp
    ├── kroA200.tsp
    ├── tsp225.tsp
    ├── pr299.tsp
    ├── lin318.tsp
    └── pr439.tsp
```

---

## 編譯

### Linux / HPC cluster（建議）
```bash
make           # 使用 Makefile（g++ -O2 -std=c++17 -fopenmp）
```

### Windows MSYS2（已知問題）
**`-O2` 和 `-O1` 在 MSYS2 g++ 15.2 上會 segfault（原因未明，疑似 ABI 問題）。**
改用 `-Os`：
```bash
g++ -Os -std=c++17 -fopenmp -Wall -o aco_tsp main.cpp
```

---

## CLI 使用方式

```
./aco_tsp <tsp_file> [options]

--algo   <AS|ACS|MMAS>    演算法（預設 MMAS）
--islands <N>              Island 數量（預設 1）
--ants   <N>              每個 island 的螞蟻數（預設 20）
--iter   <N>              總迭代次數（預設 500）
--alpha  <f>              費洛蒙指數（預設 1.0）
--beta   <f>              啟發式指數（預設 2.0）
--rho    <f>              揮發率（預設 0.1）
--q0     <f>              ACS 開採機率（預設 0.9）
--xi     <f>              ACS 局部更新率（預設 0.1）
--migrate <N>             Migration 間隔（iterations，預設 70，經實驗調參）
--optimal <f>             已知最優解（覆蓋內建表）
--seed   <N>              亂數種子（預設 42）
```

---

## 演算法設計

### AS（Ant System）
- 所有螞蟻都 deposit 費洛蒙：`Δτ = Q / L_k`
- 費洛蒙更新：`τ ← (1-ρ)τ + Σ_k Q/L_k`
- 建構規則：Roulette wheel `p ∝ τ^α · η^β`

### ACS（Ant Colony System）
- **偽隨機比例規則**：以機率 `q0` 貪心選最佳邊（開採），否則 roulette（探索）
- **局部更新**（建構時）：`τ(i,j) ← (1-ξ)τ(i,j) + ξ·τ₀`，防止過度開採
- **全域更新**（僅最優 ant）：`τ ← (1-ρ)τ + ρ/L_best`

### MMAS（Max-Min Ant System）
- 僅最優 ant（global-best 或 iteration-best）deposit 費洛蒙
- 費洛蒙夾斷至 `[τ_min, τ_max]`，防止停滯：
  - `τ_max = 1 / (ρ · L_best)`
  - `τ_min = τ_max / (2n)`
- 停滯偵測：連續 100 iter 無改善 → 重設費洛蒙至 τ_max

### Island Model
- K 個獨立 ACO 實例，各自用不同亂數種子初始化
- OpenMP `#pragma omp parallel for num_threads(K)` 平行執行
- 每 `--migrate` 次 iteration 做一次 **Ring Migration**（island i 接收 island i-1 的最優解）
- 若接收到的解更好，呼叫 `injectSolution()` 更新最優解（MMAS 同步更新 τ 邊界）

---

## TSPLIB 支援

- `EUC_2D`：整數歐氏距離（`nint(sqrt(dx²+dy²))`）
- `GEO`：球面距離（度分制轉弧度）
- `ATT`：偽歐氏距離

已知最優值內建於 `main.cpp` 的 `knownOptimal()` 函數（涵蓋 ~25 個常用 instance）。

---

## 下載測試資料

```bash
# 使用 GitHub mirror（Heidelberg 官方站台在台灣常無法連線）
python3 - <<'EOF'
import urllib.request, os
os.makedirs('data', exist_ok=True)
base = 'https://raw.githubusercontent.com/mastqe/tsplib/master/'
instances = ['eil51','berlin52','st70','eil76','rat99',
             'kroA100','ch150','kroA200','tsp225','pr299','lin318','pr439']
for name in instances:
    urllib.request.urlretrieve(f'{base}{name}.tsp', f'data/{name}.tsp')
    print(f'OK {name}')
EOF
```

---

## 更新注意事項

- **新增演算法**：繼承 `ACOSolver`，實作 `initialize()`、`runOneIteration()`、`injectSolution()`，並在 `island_model.h::makeSolver()` 和 `main.cpp` 的 `--algo` 解析中加入對應 case。
- **新增 TSPLIB instance**：下載 `.tsp` 檔放入 `data/`，在 `main.cpp::knownOptimal()` 中加入最優值。
- **實驗結果**：跑完後記得更新 `Record.md`。
- **Windows 編譯**：維持使用 `-Os` 而非 `-O2`。

---

## 已知問題

| 問題 | 說明 |
|---|---|
| Windows `-O2` segfault | MSYS2 g++ 15.2 在函式呼叫中使用 `std::getline` + STL 容器時，`-O1/-O2` 下 crash；`-Os/-Og/-O0` 正常。Linux 不受影響。 |
| 時間計時包含 migration | `elapsed_sec` 含所有同步點，不含 OpenMP 初始化。 |
