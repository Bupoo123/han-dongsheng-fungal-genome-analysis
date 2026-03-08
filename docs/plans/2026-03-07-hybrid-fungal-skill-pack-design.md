# Hybrid Fungal Skill Pack Design

## Goal
将本次 `A. latus` 双亲本分析流程沉淀为一个可复用的技能包，覆盖三类高复用任务：
1. 杂交真菌全流程分析
2. 双亲本 macrosynteny / panel B 圈图重建
3. 客户版与技术附件 Word 报告生成

同时提供一个总入口 orchestration skill，用于根据用户请求自动选择合适子 skill，而不是把所有逻辑塞进一个超大 skill。

## Package Layout
技能包由 4 个 skill 组成，全部安装到 `~/.codex/skills/` 下：

1. `hybrid-fungal-analysis-pack`
- orchestration skill
- 不直接实现分析
- 负责根据用户任务将请求路由到以下 3 个具体 skill

2. `hybrid-fungal-genome-comparison`
- 主分析 skill
- 负责双亲本杂交真菌项目的整体分析流程
- 包含样本选择、BUSCO 单基因树、`FKS1/CYP51A` 位点筛查、与 panel B 所需输入准备的流程说明

3. `parental-macrosynteny-circos`
- 重型 panel B skill
- 负责统一注释、parent assignment、strict/display blocks、circos 输出
- 适用于“只重画 panel B / 只做亲本共线性图”的任务

4. `client-ready-genome-report-docx`
- 报告 skill
- 负责客户版 `docx`、技术附件 `docx`、流程说明 `docx` 的生成与更新
- 适用于“只出报告、不重跑分析”的任务

## Why This Split
### Why not one monolithic skill
单一 skill 会带来 3 个问题：
1. 触发词过杂，不利于正确命中
2. 每次只改 panel B 时仍要加载整套报告与热点位点逻辑，浪费上下文
3. 维护成本高，后续替换某一条分析链路时容易牵一发而动全身

### Why not only three standalone skills
只有 3 个独立 skill 会缺少一个总入口，导致使用者需要自己判断该调用哪一个 skill。对于“帮我把这套杂交真菌项目重做一遍”这类请求，不如让 orchestration skill 来统一分流。

## Trigger Boundaries
### hybrid-fungal-analysis-pack
Use when:
- 用户说“整理成这套杂交真菌分析技能包”
- 用户说“重做这套双亲本真菌项目”
- 用户说“帮我跑完整客户分析”

Should route to:
- 全流程项目 -> `hybrid-fungal-genome-comparison`
- 只做 panel B / 共线性 -> `parental-macrosynteny-circos`
- 只做报告 -> `client-ready-genome-report-docx`

### hybrid-fungal-genome-comparison
Use when:
- 用户要做 `A. latus` / 杂交真菌 / 双亲本全基因组分析
- 需要同时处理 BUSCO 单基因树、耐药热点、双亲本解释
- 需要得到可用于报告的 TSV/figures/intermediate outputs

### parental-macrosynteny-circos
Use when:
- 用户要重画 panel B
- 用户要做双亲本共线性圈图/macrosynteny/circos
- 用户要把 hybrid 样本与两个亲本做 block-level 可视化比较

### client-ready-genome-report-docx
Use when:
- 用户要出客户版 `docx`
- 用户要出技术附件 `docx`
- 用户要更新报告里的图表、章节和结论口径

## Reusable Assets From This Project
### Scripts worth bundling
1. `/Users/bupoo/Github/知识库/韩东升项目/scripts/build_heavy_annotation_manifest.py`
2. `/Users/bupoo/Github/知识库/韩东升项目/scripts/build_heavy_parent_assignment.py`
3. `/Users/bupoo/Github/知识库/韩东升项目/scripts/derive_heavy_macrosynteny_blocks.py`
4. `/Users/bupoo/Github/知识库/韩东升项目/scripts/render_heavy_macrosynteny_panel_B.R`
5. `/Users/bupoo/Github/知识库/韩东升项目/scripts/generate_c43_c48_report.py`
6. `/Users/bupoo/Github/知识库/韩东升项目/scripts/normalize_augustus_annotation.py`
7. `/Users/bupoo/Github/知识库/韩东升项目/scripts/compute_parent_rbh.py`
8. `/Users/bupoo/Github/知识库/韩东升项目/scripts/derive_parental_blocks.py`

### References worth bundling
1. 当前项目中已经形成的方法学说明，尤其是：
- heavy macrosynteny rebuild design
- heavy macrosynteny rebuild implementation
2. 关键输入输出约定：
- `output/analysis/c43_c48/...`
- `output/doc/...`
3. 论文式 panel B 的方法学边界说明：
- 为什么 panel B 不是 BUSCO chord
- 什么时候用 strict blocks，什么时候用 display blocks

## Skill Content Strategy
### Keep SKILL.md lean
每个 skill 的 `SKILL.md` 只保留：
1. 何时使用
2. 决策分流
3. 最小工作流
4. 必要的输入/输出约定
5. 何时读取 `references/` 或调用 `scripts/`

### Move detailed instructions into references/
详细方法说明、文件命名规范、报告章节规范、panel B 的图形约束放进 `references/`，避免 `SKILL.md` 过长。

### Put deterministic operations in scripts/
真正可执行且会复用的步骤放进 `scripts/`，避免每次重新手写：
- 生成/更新 manifest
- parent assignment
- block derive
- panel B 渲染
- 报告生成

## Recommended Directory Skeleton
每个 skill 采用：

```text
skill-name/
├── SKILL.md
├── agents/
│   └── openai.yaml
├── references/
│   └── *.md
└── scripts/
    └── *
```

## Initial Scope Decision
本次只做这 4 个 skill，不额外拆 `FKS1/CYP51A` 专用 skill。
原因：
1. 当前耐药热点逻辑仍更适合作为主流程的一部分
2. 现在先把“主流程 + panel B + 报告”这条主干做稳定
3. 后续如果相似项目累积足够多，再单独拆 `antifungal-hotspot-screen`

## Validation Strategy
技能包完成后，至少验证以下内容：
1. 每个 skill 都有合法 frontmatter 的 `SKILL.md`
2. 每个 skill 都有 `agents/openai.yaml`
3. orchestration skill 的分流说明与 3 个子 skill 的边界一致
4. `scripts/` 中引用的项目脚本可执行或可被复制复用
5. `references/` 中不存在和 `SKILL.md` 重复的大段冗余说明

## Non-Goals
本次不做：
1. 公开发布到外部仓库
2. 把当前项目所有临时脚本都无差别塞进 skill
3. 增加自动化调度/邮件轮询逻辑到技能包中

## Recommended Next Step
按此设计创建正式 implementation plan，然后在 `~/.codex/skills/` 下落地 4 个 skill，并最少做一次结构验证。
