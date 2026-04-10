# 在线蛋白结构相似性检索小程序

你可以把 PyMOL 导出的结构文件（`.pdb` / `.cif` / `.mmcif`）作为查询输入，
程序会自动提交到 **Foldseek 在线结构搜索 API**，从网络结构数据库（如 `pdb100`、`afdb50`）检索相似蛋白。

## 新增两项实用增强

1. **支持直接用 PDB ID 查询**：`--query-pdb-id 1crn`（程序会自动从 RCSB 下载结构作为查询）。
2. **结果自动生成可点击链接**：
   - PDB 命中会生成 `rcsb.org` 结构链接
   - AlphaFold 命中会生成 `alphafold.ebi.ac.uk` 条目链接

## 功能

- 使用本地查询结构文件，在线检索结构相似蛋白
- 或直接使用 PDB ID 作为查询输入
- 支持选择多个网络数据库（例如 PDB + AlphaFold DB）
- 自动轮询任务状态并获取结果
- 输出终端 Top hits + CSV 文件，便于后续分析

## 安装

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## 用法

### 方式 A：本地结构文件

```bash
python protein_structure_screen.py \
  --query data/query.pdb \
  --databases pdb100 afdb50 \
  --top-k 30 \
  --output-csv results/remote_similar_hits.csv
```

### 方式 B：直接用 PDB ID

```bash
python protein_structure_screen.py \
  --query-pdb-id 1crn \
  --databases pdb100 afdb50 \
  --top-k 30
```

## 常用参数

- `--query`: 本地查询结构文件
- `--query-pdb-id`: 直接指定 PDB ID（二选一）
- `--databases`: 指定在线数据库，可传多个（默认 `pdb100`）
- `--mode`: Foldseek 检索模式（默认 `3diaa`）
- `--iterative`: 是否开启迭代搜索
- `--poll-interval`: 轮询时间间隔（秒）
- `--timeout-sec`: 单次 HTTP 超时与任务等待超时
- `--api-base`: API 地址（默认 `https://search.foldseek.com/api`）

## 输出

CSV 字段：

- `rank`
- `target`
- `target_url`（新增）
- `database`
- `evalue`
- `bits`
- `fident`
- `alnlen`

## 说明

- 本工具依赖第三方在线 API 的可用性与返回格式。
- 程序已对常见返回结构做兼容解析；若未来 API 字段变动，可在 `extract_hits` 函数中扩展映射。

## VS Code 一键运行（新增）

项目已提供 `.vscode/launch.json`，可以在 VS Code 的 **Run and Debug** 里直接选：

- `Protein Search: PDB ID (1crn)`
- `Protein Search: Local File`

无需手敲参数，点击运行即可。

## 一键测试脚本（新增）

```bash
bash scripts/quick_test.sh
```

脚本会自动执行：

1. Python 版本检查
2. CLI 帮助命令检查
3. 语法编译检查
4. 在线检索冒烟测试（`--query-pdb-id 1crn`）

如果当前环境网络受限（如代理 403），脚本会提示并安全退出，不会中断你本地开发流程。
