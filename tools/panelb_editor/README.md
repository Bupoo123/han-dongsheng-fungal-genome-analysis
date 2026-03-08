# Panel B Editor

本工具用于本地调整 `C43` / `C48` heavy macrosynteny panel B 的现有 SVG 成图。

## 当前支持

- 整体旋转
- 标签缩放
- 标题 / 注释显隐
- 主要配色调整
- 导出 PNG
- 导出 SVG

## 已知限制

源图中的文字已经被导出为轮廓字形，而不是可编辑的 `<text>` 节点，因此当前版本不能真正切换字体族，只能做缩放、显隐和颜色调整。

## 启动

```bash
python3 /Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/run_panelb_editor.py
```

默认地址：`http://127.0.0.1:8765`

## 导出位置

导出的文件默认写入：

`/Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/exports/`
