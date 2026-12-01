# 🧬 抗体工程化改造 · Antibody Engineering Handbook

单文件纯前端 PWA，浏览器直接打开即可离线使用，无需构建、无外部依赖、无 CDN。面向研发培训与项目评审，系统讲解抗体基础、人源化、亲和力成熟、AI 序列设计与工具链。

## 文件说明

| 文件 | 说明 |
|:---|:---|
| `index.html` | 主页面（PWA，全部内容、样式与交互内联） |
| `manifest.json` | PWA manifest，可安装到桌面/手机 |
| `sw.js` | Service Worker，仅缓存本目录资源 |
| `icon.svg` | 应用图标（矢量） |
| `icon-180.png` | Apple touch icon（180×180） |
| `icon-192.png` / `icon-512.png` | PWA 安装图标（any，位图，兼容 Chrome/Android） |
| `icon-maskable-192.png` / `icon-maskable-512.png` | PWA maskable 图标（安全区内留白，避免被裁切） |
| `favicon.ico` | 浏览器标签页图标（多尺寸） |
| `make_icons.py` | 图标生成脚本（`cairosvg` + `Pillow`，可复现） |
| `tests/run.js` | 零依赖 Node 校验（结构、锚点、相对链接、PWA 作用域、内联脚本语法） |

## 内容模块

| 模块 | 内容 |
|:---|:---|
| **00 抗体基础** | IgG 结构、Fab/Fc/Fv/scFv/VHH；FR/CDR；IMGT 与 Kabat 编号（含 Chothia/AbM/Martin）；编号在工程化与 QC 中的选择；Vernier zone、VH/VL 界面、canonical 残基、VHH hallmark |
| **01 抗体人源化** | 免疫原性与人源化目标；实验筛选（germline 比对 → 简并碱基 → 建库 → 多轮淘选 → 测序 → 回复突变/保留人源决策）；计算设计（CDR 移植四步）；WeMol、BioPhi、本地 Humanization 三种方案的原理与流程对比；人源度（germline/CVI/OASis/Sapiens）与结构/可开发性 QC 清单 |
| **配套分析模块** | 本机 Humanization 流水线的配套模块按决策点串联：人源度评分、稳定性预测（ThermoMPNN）、免疫原性、BioPhi 交叉验证、IgFold/Boltz-2 结构预测、PTM 暴露、pI/电荷、TAP 可开发性、ProteinMPNN 适配器；并说明专利/USAN/粘度/溶解度属于延伸检查而非培训主线 |
| **案例** | 鼠源 4D5 锁定曲妥珠单抗同类胚系（IGHV3-66 / IGKV1-39）后的人源化输出，以及与上市抗体可变区的逐位差异（V0–V3/Vmin、CDR-H2 与 FR 位点、PTM 位点） |
| **02 亲和力成熟** | 虚拟亲和力成熟（结构/能量与 AI 方法）；实验筛选（CDR 简并建库、噬菌体多轮淘选、复筛与测序）；Golden Gate 一锅法建库；`tools/maturation/` 三件套引物工具 |
| **03 AI 序列设计** | ProteinMPNN 的消息传递 + 随机顺序自回归原理；ThermoMPNN 的 ΔΔG 预测；在 CDR 生成、框架稳定化、去 PTM、与 RFdiffusion/AntiFold 联用中的应用与边界 |
| **04 工具导航** | 蛋白分析、抗体编号与分区、多序列比对、建库引物、结构/设计/靶点工具；外部数据库与平台；按任务选工具的决策表 |
| **附录** | 术语表与参考文献 |

## 交互与配图

- 左侧固定目录 + 滚动高亮（Scrollspy）+ 阅读进度条 + 全文阅读时间估算。
- **目录搜索与折叠**：按 `/` 聚焦搜索框，实时筛选章节；分组标题可点击/回车折叠，滚动时自动展开当前组。
- **键盘可达性**：编号切换、CDR 移植 stepper 支持方向键/Home/End 切换；`Esc` 关闭大图与侧栏，`Home` 回到顶部。
- **IMGT / Kabat / Chothia / AbM 编号切换**：动态重绘 VH 的 FR/CDR 分区图，并同步高亮 CDR 边界表；打印时自动输出全部四套静态图。
- CDR 移植四步 stepper；可开发性 QC 勾选清单（仅本地交互，不上传）。
- 全部配图为内联 SVG（抗体 Y 形结构、FR/CDR 线性排布、Golden Gate 组装、ProteinMPNN 消息传递），点击可放大，离线可用。
- 长表格在窄屏提供横向滑动提示；打印样式会展开术语表并避免卡片/图表跨页断裂。

## 使用方法

```bash
# 直接用浏览器打开（file:// 下也可离线阅读，但不会注册 Service Worker）
xdg-open tools/antibody-engineering/index.html      # Linux
open tools/antibody-engineering/index.html          # macOS
```

通过 HTTP/HTTPS 部署后，首次在线访问会注册 `sw.js` 并缓存本页资源；之后断网仍可打开，浏览器也可按 PWA 方式安装。培训时可用页面右上角「打印 / 导出讲义」按钮或 `Ctrl/Cmd + P` 打印；打印会自动展开术语表并附上四套编号图。

## 图标生成

```bash
pip install cairosvg Pillow
python3 tools/antibody-engineering/make_icons.py
```

脚本从 `icon.svg` 生成 `icon-180.png`、`icon-192/512.png`、`icon-maskable-192/512.png` 与 `favicon.ico`；修改图标后请重跑并同步 `sw.js` 的缓存版本号。

## 测试

```bash
node tools/antibody-engineering/tests/run.js
```

校验项：

- `manifest.json` 的 `start_url`/`scope`/图标（any + maskable 192/512）/主题色；
- `sw.js` 的缓存前缀与资源列表、目录作用域；
- 图标 PNG 尺寸、maskable 资源与 `favicon.ico` 是否存在；
- `index.html` 的章节 id 与所有 `#anchor` 是否可解析；
- 相对链接（`../...`）指向的文件是否存在；
- 内联脚本语法（`vm.Script` 解析）；
- 交互钩子（目录搜索、打印 ribbon、大图、快捷键）是否存在；
- 无外部脚本/CDN、无绝对本地路径。

## PWA 作用域

- `manifest.json` 使用 `start_url: "./index.html"`、`scope: "./"`。
- `sw.js` 安装时缓存本目录核心文件；`fetch` 仅拦截同源且位于本目录前缀下的 GET 请求，其他目录（如 `tools/protein-analyse/`）直接放行。
- 修改缓存策略时，请同步更新 `sw.js` 中的 `CACHE` 版本号。

## 内容口径与免责声明

- 编号范围、CDR 边界以 IMGT、Kabat、Chothia、AbM 的经典定义为准；不同软件（ANARCI、IgBLAST、IMGT/V-QUEST）在个别边界上可能有细微差异，正式报告应注明所用方案与工具版本。
- 人源化、亲和力成熟与 AI 设计结论均需实验验证；本页不构成医疗、注册或投资建议。
- 外部工具与平台名称归各自权利人所有；链接仅指向官方或长期维护入口。
