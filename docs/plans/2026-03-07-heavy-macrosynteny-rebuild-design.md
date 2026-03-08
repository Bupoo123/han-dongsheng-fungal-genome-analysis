# A. latus Panel B 中重型复刻设计

## 背景
当前 `panel B` 已经从 `BUSCO chord` 升级到了 `parent-assigned syntenic block circos`，但仍然与参考论文图存在明显差距。差距不在配色或排版，而在数据层级：

1. 当前输入仍以 `augustus draft annotation + reciprocal best hit (RBH)` 为主。
2. 当前 block 是在样本内按连续同亲本基因折叠得到，属于高可信简化版，不是高覆盖 macrosynteny。
3. 当前图仍然保留了较多未归属、未折叠、或局部不稳定区域，因此环带和连线都不够满。

用户已明确要求不走展示性妥协路线，而是走“中重型复刻”，目标是让 `B` 图在方法和观感上都明显接近论文中的 macrosynteny 圆图。

## 目标
重建 `C43` 和 `C48` 的 `panel B`，采用接近文献的方法链：

1. 统一、可追溯的样本与亲本注释输入。
2. 比当前 `RBH` 更稳健的亲本归属策略。
3. 面向 macrosynteny 的 block 识别，而不是仅靠简单连续折叠。
4. 每株样本单独一张 circos 图，结构接近论文：
   - 上半圈：两个亲本
   - 下半圈：样本杂交块
   - 中心：高覆盖连线
   - 外圈：足够密的 segment/assignment 轨道

## 不再采用的路线
以下路线不再作为主线：

1. 继续在当前 `BUSCO chord` 上修图。
2. 仅通过降低阈值把现有 block 图“画满”。
3. 只使用 `RBH` 直接作为最终亲本 assignment。

这些路线可以用于展示或中间检查，但不作为最终交付方法。

## 推荐方法链

### 1. 输入冻结
主输入固定为：

1. `C43` 组装序列
2. `C48` 组装序列
3. `A. spinulosporus` 亲本参考基因组
4. `A. quadrilineatus` 亲本参考基因组

对照 `A. latus` 可用于验证和方法检查，但不进入 panel B 的主体构图。

### 2. 注释层统一
为避免不同来源注释质量差异过大，采用统一流程重建样本与亲本的可比注释集：

1. 优先复用公开可获得的高质量注释；若缺失，则统一重预测。
2. 输出统一的：
   - `GFF3`
   - `FAA`
   - `gene order`
   - `genomic coordinates`
3. 保证样本与亲本的命名、排序、坐标提取逻辑一致。

### 3. Orthology / Parent Assignment 升级
当前单次 `RBH` 过于简化。升级后采用“序列同源 + 邻域一致性”的 parent assignment：

1. 先做样本蛋白与两个亲本蛋白的全量同源比对。
2. 对每个样本基因生成：
   - best hit
   - second-best hit
   - bitscore gap
   - coverage
   - parent side consensus
3. 引入局部邻域平滑：
   - 若连续多个基因稳定指向同一亲本，则提高该区域 parent confidence。
   - 若单个基因孤立跳转，则保留为低可信或待定。

这一步的目标不是强行把所有基因都分到亲本，而是减少当前 `unassigned` 并提高区域级稳定性。

### 4. Macrosynteny Block 识别
block 不再简单定义为“连续同亲本基因”。正式版采用两层结果：

1. `strict blocks`
   - 只保留高可信、连续、方向一致的 block
   - 用于技术附件
2. `display blocks`
   - 在满足最低可信门槛的前提下，允许更小、更密的块进入 circos
   - 用于客户版 panel B

block 输出至少包含：

1. sample scaffold
2. sample span
3. parent scaffold
4. parent span
5. parent assignment
6. n_genes
7. support summary
8. display/use flag

### 5. 可视化层重构
最终 `B` 图采用文献导向的 circos 结构：

1. 两个亲本各占上半圈
2. 样本端按 `display blocks` 分段，不再用整条 scaffold 占位
3. 中心画高覆盖 block link
4. parent 端和 sample 端都增加细粒度 assignment / density 轨道
5. 标签极简，说明文字移到图注

### 6. 双版本交付
最终同时交付：

1. 客户版 `B`
   - 更接近论文图
   - 更强调视觉叙事和双亲本宏共线性
2. 技术版 `B`
   - 保留更严格的 block 定义和统计表
   - 便于内部解释方法边界

## 成功标准
满足以下条件才算完成：

1. `B` 图主结构明显接近论文图，而不是简化 chord/block 示意图。
2. `C43` 和 `C48` 各有一张单独的 high-coverage macrosynteny circos。
3. 中心连线和下半圈样本 segment 明显比当前版本更密。
4. 输出附带 block 表和 assignment 表，可解释每条主要 link 的来源。
5. 图面不再主要依赖“调颜色/调空白”，而是依赖升级后的分析层。

## 风险与边界
1. 当前样本是 scaffold 级组装，不是染色体级组装，最终仍可能与论文存在一定差距。
2. 如果重注释后的 parent assignment 仍有大比例不确定，图面仍会保留部分空白。
3. 这条路线计算量明显高于当前简化方案，需要重跑注释、同源和 block 流程。

## 当前结论
进入执行时，应以“方法升级”为主，而不是继续在现有图上微调。现有 dense 图保留为中间版本，但不再作为最终方向。
