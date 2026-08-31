# Abaqus/CAE 2022：规则化二维/三维 2∶1 过渡网格插件

版本：`3.0.0`

本插件处理拓扑/离散层面的 `2∶1` 过渡，不调用 `seedEdgeByBias` 做连续尺寸渐变。
3.0 版把全四边形、全六面体策略改为“规则 mapped 模板 + solid sweep”，目标是让粗区、
细区保持结构化，只把少量奇异节点限制在过渡带内。该策略参考 HyperMesh 公开文档所述的
mapped quad、相邻过渡层、实体可映射分块及源面—目标面扫掠工作流，不复制其专有算法。

## 1. 四个菜单入口

插件位于 `Plug-ins -> 2:1 Transition Mesh`：

1. `Create 2-D regular transition plate...`
   - 创建壳或平面应力平板；
   - 左、右、下、上任选两个或三个过渡边；
   - 不勾选全四边形时保留稳健的 `QUAD4 + TRI3` 相容模式；
   - 勾选全四边形时使用规则成对模板，严格只生成 `QUAD4`。

2. `Create 3-D regular transition solid...`
   - 从 `X-/X+/Y-/Y+/Z-/Z+` 任选两个或三个过渡面；
   - 不勾选全六面体时保留相容 `C3D4` 边二分模式；
   - 勾选全六面体时先生成规则全四边形源面，再扫掠为 `HEX8/C3D8R`；
   - 扫掠轴可选 `Auto/X/Y/Z`。

3. `Refine selected mesh region...`
   - 二维：拾取一个平面、四边、结构化 `QUAD4` 块并在输出副本中替换；
   - 三维普通模式：拾取 `TET4` 区域并自动传播闭合；
   - 三维规则全六面体模式：拾取规则 Cartesian `HEX8` 部件中的矩形单元块，重划分完整
     输出副本；
   - 源部件始终不修改。

4. `Legacy: match meshed face boundary...`
   - 读取已划分四边平面面的四条边界节点链；
   - 创建边界坐标逐点相同的独立壳网格。

## 2. 规则全四边形模板

单个细边“两段”对粗边“一段”的孤立四边形块，外边界边数为奇数，数学上无法完全由
四边形封闭。3.0 版因此不再把每个三角形/四边形加面心后全域细分，而是沿界面每两个
粗格布置一个固定模板：

- 细侧：4 个半尺寸边段；
- 粗侧：2 个全尺寸边段；
- 模板内部：3 个共线节点、6 个 `QUAD4`；
- 模板外的粗格和细格保持规则，不增加面心节点；
- 异常价节点只出现在一层过渡带内。

集合 `REGULAR_TEMPLATE_QUADS` 标记模板单元，`FINE_QUADS` 和 `COARSE_QUADS` 分别
标记规则细区、粗区，`ALL_QUADS` 包含全部四边形。

模板有一个明确约束：每条过渡带沿切向覆盖的细区宽度必须是偶数个粗底格。若为奇数，
插件会报出具体方向和当前跨度；请增加一个底格或调整对应偏移。这个限制避免隐藏的
三角形、悬挂节点或不规则面心扇形。

## 3. 规则全六面体策略

全六面体模式不再执行 `TET4 -> 4 HEX8` 重心转换。新版步骤为：

1. 自动或按用户指定选择扫掠轴；
2. 在垂直于扫掠轴的源截面上布置规则全四边形 2∶1 模板；
3. 保持源面拓扑，将其逐层扫掠到目标面；
4. 生成严格共面的 `HEX8/C3D8R`，公共四边形面成对匹配；
5. 生成后检查 scaled Jacobian 和边长比，未达到界面阈值即停止创建。

若所选过渡面只涉及两个坐标轴，`Auto` 会优先选未参与过渡的轴作为扫掠轴，使全部拓扑
合并发生在 mapped 源面中。若选择 `X/Y/Z` 三个轴，源面承担其中两个方向的网格线合并，
扫掠轴采用突变的成对细层/粗层高度实现第三方向 `2∶1` 尺度步进；截面拓扑沿扫掠轴保持
一致。这是规则可扫掠网格，不是任意三维 octree 六面体闭合模板。

集合包括：

- `ALL_HEXES`、`REGULAR_SWEEP_HEXES`；
- `SOURCE_REGULAR_TEMPLATE_QUADS`、`SOURCE_FINE_QUADS`、`SOURCE_COARSE_QUADS`；
- `FINE_SWEEP_LAYERS`、`COARSE_SWEEP_LAYERS`；
- `FACE_XMIN` 至 `FACE_ZMAX`。

## 4. 质量控制

全四边形/全六面体选项下可设置：

- `Minimum scaled Jacobian`：默认二维 `0.25`、三维 `0.20`；
- `Maximum edge aspect ratio`：默认二维 `5.0`、三维 `8.0`。

质量检查使用生成后实际物理坐标。结果会写入命令返回字典的
`minimumScaledJacobian` 和 `maximumEdgeAspectRatio`。插件检查不能代替 Abaqus 的
`Verify Mesh`；正式计算前仍应检查扭曲度、翘曲、最小角、Jacobian 和分析单元公式。

## 5. 二维操作与局部共节点

### 新建平板

1. 输入宽高和粗底格 `nx/ny`；
2. 选择两个或三个互不重复的过渡边；
3. 输入各边到细区的粗格层数；
4. 勾选 `Generate all QUAD4 (regular paired mapped template)`；
5. 设置质量阈值并创建。

默认 `nx=10, ny=6, LEFT + BOTTOM, offset=2 + 2` 满足模板偶数周期。

### 局部二维细化

1. 在 Part 上下文显示已划分网格；
2. 选择 `2-D rectangular QUAD4 patch`；
3. 输入四向 inset；
4. 勾选全四边形；
5. Continue 后拾取一个连通的平面四边形块。

插件复制源部件，只删除输出副本的所选单元。规则模板复制所选块的四条完整边界节点链，
不在边界上新增节点；新单元直接复用这些节点标签，因此与未改动周边在同一部件中严格
共节点。所选块必须无孔、无分叉、四边直且两组对边分段数相等；中央细区的 X/Y 跨度
均须满足偶数周期。

## 6. 三维局部全六面体

规则局部全六面体要求：

- 源部件全部是线性 `HEX8`；
- 节点形成均匀 Cartesian 规则砖体；
- 部件没有孔洞、缺格或混合单元；
- 拾取单元形成一个完整矩形盒；
- mapped 源面上的过渡带满足偶数周期。

插件根据拾取盒确定细区，重新生成**完整输出砖体副本**，使内部过渡面全部共节点；不会再
把任意 `TET4/HEX8` 先分解再做面心、体心重构。复杂曲面实体应先在 Abaqus/CAE 中分区为
一向可扫掠块，再逐块处理。若现有装配依赖外表面节点逐点连接，重划分后仍需检查相邻
部件接口；插件不会自动修改另一个部件。

普通三维局部模式仍支持 `TET4` 边二分闭合，但它不是规则全六面体模式。

## 7. 安装

把整个 `TransitionMesh2to1` 文件夹复制到：

```text
%USERPROFILE%\abaqus_plugins\
```

确认最终存在：

```text
%USERPROFILE%\abaqus_plugins\TransitionMesh2to1\transitionMesh_plugin.py
```

重启 Abaqus/CAE 2022 后打开 `Plug-ins -> 2:1 Transition Mesh`。

## 8. 示例与检查

- `examples/create_plate_no_gui.py`：规则全四边形三侧平板；
- `examples/create_solid_no_gui.py`：规则全六面体 XYZ 示例；
- `examples/transition_mesh_preview.svg`：黄色为六四边形模板，蓝色为规则细区，灰色为粗区；
- `examples/transition_solid_preview.vtk`：可在 ParaView 查看；
- `tests/`：拓扑、边界复用、质量、GUI 内核适配和 Python 2 语法检查用例。

普通 Python 测试：

```text
python -m unittest discover -s tests -v
```

## 9. 公开策略依据

- Altair HyperMesh `Refine: Auto Quads`：要求规则 mapped quad 初始网格，并可使用相邻
  过渡层或手动指定过渡单元；
  https://help.altair.com/hwdesktop/hwx/topics/pre_processing/meshing/mesh_refine_auto_t.htm
- Altair HyperMesh `Partition Solids for Mappability`：复杂实体需先分割为一向或三向可映射
  块，再从源面向目标面延伸网格；
  https://help.altair.com/hwdesktop/hwx/topics/pre_processing/meshing/meshing_solid_map_parition_for_mappability_t.htm

## 10. 已知边界

- 本插件实现自己的公开工作流兼容策略，不是 HyperMesh 网格器的复制品；
- 规则全四边形模板要求过渡带切向跨度为偶数；
- XYZ 全六面体的第三方向是 paired layer-height step，不是通用三维 octree sheet-collapse；
- 局部规则全六面体只接受完整、均匀 Cartesian `HEX8` 砖体和矩形拾取盒；
- 曲面、多块体、孔洞、非结构六面体需要先做几何分区/映射准备；
- 输出是新的孤立网格部件；材料截面、集合、接触和装配替换应在正式分析前复核。
