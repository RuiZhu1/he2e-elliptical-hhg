<div align="center">

<p>
  <a href="README.md">English</a> &nbsp;·&nbsp; <strong>简体中文</strong>
</p>

<br />

<h1>全 6D 椭圆偏振氦原子<br />双电子合作律与坚挺量子纠缠</h1>

<p>
  <em>全球首次全维（6D）速度规范双电子含时薛定谔方程椭圆偏振高次谐波模拟——在深圳灵晟超算上推进至 293 通道、5,880 万复数未知数。</em>
</p>

<p>
  <a href="https://ruizhu1.github.io/he2e-elliptical-hhg/zh.html"><strong>🚀 打开实时交互 6D 实验室（中文）↗</strong></a>
  &nbsp;&nbsp;·&nbsp;&nbsp;
  <a href="https://ruizhu1.github.io/he2e-elliptical-hhg/"><strong>Live 6D Interactive Lab (EN) ↗</strong></a>
  &nbsp;&nbsp;·&nbsp;&nbsp;
  <a href="paper/manuscript_prl.pdf"><strong>4 页 PRL 手稿 (PDF)</strong></a>
</p>

<br />

<img src="docs/assets/hero_6d_ellip_live.svg" alt="全 6D 椭圆偏振氦原子合作律与坚挺量子纠缠实时动画" width="100%" />

<sub><em>以上为纯矢量 60fps 动态演示（直接由深圳灵晟 11 点全 6D 速度规范扫描与 5,880 万未知数 293 通道数据驱动）。点击上方 <strong>打开实时交互 6D 实验室</strong>，即可平滑拖动椭偏率 ε = 0.00 → 0.50、360° 旋转 6D 椭圆电场并实时悬停读数。</em></sub>

</div>

<br />

---

<div align="center">

| 合作衰减率比 `α_DER / α_SER` | 椭偏半高宽缩窄 `ε₁/₂` | DER 光子圆偏振度 `|S₃|/S₀` | 再碰撞雪崩 vs. 6D 纠缠存活 |
| :---: | :---: | :---: | :---: |
| **`2.13`** | **`0.150 → 0.103`** | **`0.73 – 0.92`** | **`暴跌 6.1×10⁴×` · `纠缠稳守 67–75%`** |
| *零自由参数平方律（理论值 2.0）* | *比值 `0.685 ≈ 1/√2`（293ch ≤ 0.10）* | *非共线双电子回核赋予高圆偏振* | *中等椭偏率成为分离量子纠缠的超快开关* |

</div>

---

## 踏入全 6D 无人区的两条普适物理定律

引入椭圆偏振会打破轴对称性，将所有磁量子数 $M_L \in [-L, L]$ 全面耦合，必须求解**真正不降维的全六维（6D = 3D+3D）**双电子薛定谔方程。此前全世界所有第一性原理双电子 HHG 模拟均局限于 1D+1D 模型或线偏振 5D（$M_L=0$）对称。

本项目在深圳灵晟超算（高达 2,880 鲲鹏核）上完成了 400 nm、$I = 0.90 \times 10^{15}\,\mathrm{W/cm^2}$ 氦原子的 **11 点全 6D 速度规范扫描（$\varepsilon = 0.00 \to 0.50$）**、同网格无关联（$V_{ee}=0$）与径向单极（$K_{\max}=0$）对照剖析，以及 **5,880 万未知数（293 通道，$l_{\max}=4, L_{\max}=6, \Delta t = 0.005$）** 严格收敛基准，揭示出两条简洁而深刻的物理规律：

### 01 · 零自由参数“双电子合作椭偏律”
单电子回核就像在横向侧风（椭偏率 $\varepsilon$）中掷回旋镖，产额按高斯衰减 $Y_{\mathrm{SER}}(\varepsilon) \propto e^{-\alpha_{1\mathrm{e}}\varepsilon^2}$。而双电子重组（DER，100–155 eV，经 $V_{ee}=0$ 对照证实亮出 **`1.18 × 10⁵ 倍`**）要求**两个连续态电子同时顶着侧风、在同一瞬间精准重合于 $\mathrm{He}^{2+}$ 核**。两份回核概率相乘，直接给出零自由参数平方律：

$$\frac{Y_{\mathrm{DER}}(\varepsilon)}{Y_{\mathrm{DER}}(0)} \;\approx\; \left[\frac{Y_{\mathrm{SER}}(\varepsilon)}{Y_{\mathrm{SER}}(0)}\right]^2 \;=\; \exp\!\bigl(-2\alpha_{1\mathrm{e}}\varepsilon^2\bigr)$$

| 物理区间 / 谐波阶次 | 光子能量 (eV) | 衰减指数 $\alpha$ | 半高宽 $\varepsilon_{1/2}$ | $\varepsilon = 0.30$ 相对产额 |
| :--- | :---: | :---: | :---: | :---: |
| **3D Tong–Lin 单电子 SAE H21** | 65.1 | 33.0 | 0.145 | `5.04 × 10⁻²` |
| **6D 氦单电子 SER（H17–H23 均值）** | 52.7–71.3 | **30.8** | **0.150** | `7.28 × 10⁻²` *(H21)* |
| **6D 氦双电子 DER（洁净平台均值）** | 102.3–145.7 | **65.6** | **0.103** | `1.98 – 5.61 × 10⁻³` |
| **双电子合作律预言 $[Y_{\mathrm{SER}}]^2$** | — | **61.5** | **0.106** | — |
| **293 通道收敛基准（5,880 万未知数）** | 125–155 | **76.7** *($\varepsilon=0.20$)* | **0.095** | — |

- **$K_{\max}=0$ 横向排斥解剖**：关掉角向 $k \ge 1$ 推力后，高能截止端（`H45/H47`）仍严守 $2\alpha_{\mathrm{SER}}$ 运动学定律，而中段平台（`H33/H35/H43`）暴露出横向库仑推搡导致的衰减陡化（$\alpha: 43.0 \to 63.9$）。
- **高圆偏振 DER 光源**：非共线二维回核速度赋予 DER 谐波高达 **`0.41–0.44`**（293ch, $\varepsilon=0.20$）、**`0.60–0.73`**（$\varepsilon=0.30$）乃至 **`0.86–0.92`**（$\varepsilon=0.45\text{--}0.50$）的圆偏振度 $|S_3|/S_0$。

### 02 · 再碰撞雪崩 vs. 坚挺的 6D 量子纠缠
当 $\varepsilon$ 从 `0` 增至 `0.50`，DER 中位功率暴跌 **`6.10 × 10⁴ 倍`**，双连续态布居 $P_{\mathrm{II}}$ 暴跌 **`220 倍`**（第一周期后暴跌 `1,220 倍`）。然而，精确两宇称扇区 6D 施密特分解揭示出一个反直觉反转：**激光驱动的 6D 量子纠缠 $\Delta S_{\mathrm{vN}}(\varepsilon)$ 并没有崩塌**——在 $\varepsilon=0.45$ 依然坚挺保留 **`75%`**，在 $\varepsilon=0.50$ 保留 **`67%`**；在 5,880 万未知数 **293 通道收敛基准**（$\varepsilon=0.20$）中，95–155 eV DER 已熄灭 **`35.5 倍`**（仅剩 `2.82%`），而 $\Delta S_{\mathrm{vN}}$ 仍稳守 **`75.1%`**，紧紧跟随单电离率（`79.1%`）。由此，中等椭偏率（$\varepsilon \approx 0.20\text{--}0.30$）成为**关闭再碰撞、纯净分离“离子–光电子 6D 纠缠”的超快光学开关**。

### 03 · 精确幺正 6D 速度规范与 5,880 万未知数收敛
在有限角动量截断下，$[\hat{x}_{j,\mathrm{trunc}}, \hat{y}_{j,\mathrm{trunc}}] \neq 0$ 会在长度规范中按 $r_j^2$ 放大虚假横向力矩。本项目通过解析旋转算符 $\hat{\mathbf{n}}_A(t)\cdot\hat{\mathbf{r}}_j = e^{-i\theta_A(t)L_z}\hat{x}_j e^{i\theta_A(t)L_z}$ 构建精确幺正 6D 速度规范：
- **6D $SO(3)$ 旋转不变性**：`1.9 × 10⁻¹⁴`（灵晟 ARMv8+SVE 实测 `7.99 × 10⁻¹⁵`）
- **手性镜像对称性（$\varepsilon \leftrightarrow -\varepsilon$）**：`1.1 × 10⁻¹⁴`
- **跨代码单电子黄金基准（$V_{ee}=0$ 对比独立 3D Mode 44，$\varepsilon=0.35$）**：`< 2.6 × 10⁻⁹`
- **293 通道（$\Delta t = 0.005$）小 $r$ 离心奈奎斯特噪声底**：`5.3 × 10⁻¹⁶`（$\varepsilon=0$）与 `7.2 × 10⁻¹⁸`（$\varepsilon=0.20$），交换对称残差 `≤ 6.7 × 10⁻¹⁵`。

---

<details>
<summary><strong>一键开启 GitHub Pages 实时 6D 交互实验室 &amp; 编译复现命令</strong></summary>

<br />

- **开启 GitHub Pages（永久免费、手机电脑直接拖拽交互）**：
  打开仓库 **Settings → Pages → Build and deployment: Deploy from a branch → `main` / `/docs` → Save**，即可访问：
  - 中文 6D 实验室：`https://ruizhu1.github.io/he2e-elliptical-hhg/zh.html`
  - English 6D Lab：`https://ruizhu1.github.io/he2e-elliptical-hhg/`
- **本地 7 项数学与跨代码自动审计**：
  ```bash
  python3 tests/test_6d_ellip_verification.py
  ```
- **深圳灵晟编译与作业提交（BiSheng `clang++` + HMPI）**：
  ```bash
  bash scripts/lineshine_build.sh
  dlogin
  dsub -s scripts/lineshine_donau_6d_smoke_and_scaling.sh
  dsub -s scripts/lineshine_donau_6d_he_ellip_scan_4n.sh
  dsub -s scripts/lineshine_donau_6d_he_ellip_293ch_conv_8n.sh
  ```
- **一键重绘全部 PRL 矢量图与汇总 JSON**：
  ```bash
  python3 scripts/make_prl_figures.py
  ```

</details>

<br />

<div align="center">
  <sub><strong>朱瑞 / Rui Zhu</strong> (<a href="https://orcid.org/0009-0001-9109-8618">ORCID 0009-0001-9109-8618</a>) &amp; <strong>Marcelo F. Ciappina</strong> (<a href="https://orcid.org/0000-0002-1123-6460">ORCID 0000-0002-1123-6460</a>) · 广东以色列理工学院（GTIIT）&amp; 以色列理工学院（Technion）</sub>
</div>
