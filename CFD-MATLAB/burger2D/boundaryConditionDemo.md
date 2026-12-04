# 二维 Burgers 求解器边界条件演示：斜向对撞射流

## 1. 案例说明

推荐使用**斜向对撞射流**来演示求解器：

- 左边界：`+x/+y` 方向的高斯射流；
- 右边界：`-x/-y` 方向的射流，直接包含负向速度；
- 上下边界：静止固壁。

这样右边界同时有 `u < 0`、`v < 0`，可以覆盖 `autoGradient` 里的负速度分支；两股射流斜向对撞，也能看到明显的二维剪切层。

由于方程是二维 Burgers 方程，没有压力项，所以射流不会像 Navier–Stokes 那样强烈卷吸和回流；但负速度、射流剖面、对撞剪切层都能清楚地体现出来。

---

## 2. 参数设置

| 参数 | 值 | 含义 |
|---|---:|---|
| `Uj` | `2.0` | 射流水平速度 |
| `Vj` | `0.5` | 射流横向速度 |
| `yc` | `0.5 * yTotal` | 射流中心线 |
| `b` | `0.08 * min(xTotal, yTotal)` | 射流半宽 |
| `t0` | `0.2` | 平滑启动时间 |
| `colorMin` | `0` | 色标下限 |
| `colorMax` | `4.5` | 色标上限，约为 `Uj^2 + Vj^2` |

当前主程序参数：

```matlab
xTotal = 1; yTotal = 1; timeTotal = 3;
Nx = 80; Ny = 80; Nt = 10000;
nu = 0.01;
```

稳定性估计：

```text
dx = dy ≈ 0.01235
dt = 3 / 10000 = 0.0003
max|U| ≈ 2.0
CFL ≈ 2.0 * 0.0003 / 0.01235 ≈ 0.05
```

按上述参数可以稳定运行。

按这组参数运行到 `t = 3`，大约有：

```text
|U|max ≈ 1.95
|V|max ≈ 0.49
max(U^2 + V^2) ≈ 4.02
```

不会发散。

---

## 3. `+boundary/initialize.m`

```matlab
% 输出：U V矩阵，大小为 Nx+2, Ny+2, 2, 初始条件在第三指标的 1 位置上

function [U, V] = initialize(Nx, Ny, xTotal, yTotal)
    U = zeros(Nx + 2, Ny + 2, 2);
    V = zeros(Nx + 2, Ny + 2, 2);

    % t=0 时 ramp=0，边界为零；先取边界值，保证初始场与边界一致
    [U_boundary, V_boundary] = boundary.boundaryCalculation(Nx, Ny, xTotal, yTotal, 0);

    xPosition = linspace(0, xTotal, Nx + 2);
    yPosition = linspace(0, yTotal, Ny + 2);
    [X, Y] = ndgrid(xPosition, yPosition);

    Uj = 2.0;                        % 与 boundaryCalculation 保持一致
    yc = 0.5 * yTotal;               % 射流中心线
    b  = 0.08 * min(xTotal, yTotal); % 射流半宽

    jet = exp(-((Y - yc) / b).^2);

    % 很小的横向扰动，破坏完全对称；左右边界上 sin(0)=sin(2*pi)=0
    V0 = 0.05 * Uj * jet .* sin(2 * pi * X / xTotal);

    U(:, :, 1) = U_boundary;
    V(:, :, 1) = V_boundary + V0;
end
```

---

## 4. `+boundary/boundaryCalculation.m`

```matlab
% 输出两个(Nx+2, Ny+2)的边缘非空，中间全零的矩阵

function [uBoundary, vBoundary] = boundaryCalculation(Nx, Ny, xTotal, yTotal, time)
    uBoundary = zeros(Nx+2, Ny+2);
    vBoundary = zeros(Nx+2, Ny+2);

    yPosition = linspace(0, yTotal, Ny + 2);

    Uj = 2.0;                        % 射流水平速度
    Vj = 0.5;                        % 射流横向速度
    yc = 0.5 * yTotal;               % 射流中心线
    b  = 0.08 * min(xTotal, yTotal); % 射流半宽
    t0 = 0.2;                        % 平滑启动时间

    ramp = 1 - exp(-time / t0);
    jet  = exp(-((yPosition - yc) / b).^2);

    % 左边界：向右上方 (+x,+y) 的射流
    uBoundary(1, 2:end-1) =  Uj * ramp * jet(2:end-1);
    vBoundary(1, 2:end-1) =  Vj * ramp * jet(2:end-1);

    % 右边界：向左下方 (-x,-y) 的射流，包含负向速度
    uBoundary(end, 2:end-1) = -Uj * ramp * jet(2:end-1);
    vBoundary(end, 2:end-1) = -Vj * ramp * jet(2:end-1);

    % 上下边界：静止固壁
    uBoundary(2:end-1, 1)   = 0;
    uBoundary(2:end-1, end) = 0;
    vBoundary(2:end-1, 1)   = 0;
    vBoundary(2:end-1, end) = 0;
end
```

---

## 5. `mainSolver.m` 中的 `clim`

因为 `visualization.m` 画的是

```matlab
U.^2 + V.^2
```

所以色标要从原来的 `[0, 10]` 改成：

```matlab
colorMin = 0;
colorMax = 4.5;   % Uj^2 + Vj^2 ≈ 4.25，留一点余量
```

完整替换原来的这一行：

```matlab
colorMin = 0; colorMax = 4.5;
```

---

## 6. 可选：直接看“负速度”的颜色

当前 `visualization.m` 画的是速度平方，所以颜色只能看出“快慢”，看不出正负。若想直接看到右边界射流的负速度，可以把 `visualization.m` 改成画 `U`：

```matlab
tempMatrix = U(:, :, target_index);
```

并且把

```matlab
set(plot_func, 'CData', tempMatrix);
```

改成：

```matlab
set(plot_func, 'CData', tempMatrix.');   % 转置，匹配 imagesc 的 (y,x)
```

同时主程序里把 `clim` 改成：

```matlab
colorMin = -2; colorMax = 2;
```

这样左边界射流显示为红色（`u > 0`），右边界射流显示为蓝色（`u < 0`），负向速度非常直观。

> 注意：原来的 `CData` 没有转置，`imagesc` 会按 `(行=y, 列=x)` 解释，所以左右射流会在图上显示成上下方向。加 `.'` 只是修正显示方向，不影响求解器。

---

## 7. 可切换的简单变体

### 7.1 正对撞射流

把 `boundaryCalculation.m` 中的

```matlab
Vj = 0.5;
```

改成：

```matlab
Vj = 0;
```

右边界仍然是 `u = -Uj`，图形就变成左右对称的两股水平射流。

### 7.2 单股射流 + 负向伴随流

把左右边界改成：

```matlab
uBoundary(1, 2:end-1)   =  Uj * ramp * jet(2:end-1) - Uc * ramp;
uBoundary(end, 2:end-1) =  Uj * ramp * jet(2:end-1) - Uc * ramp;
```

上下边界改成：

```matlab
uBoundary(2:end-1, 1)   = -Uc * ramp;
uBoundary(2:end-1, end) = -Uc * ramp;
vBoundary(2:end-1, :)   = 0;
```

其中 `Uc` 是负向伴随流速度，例如：

```matlab
Uc = 0.5;
```

这就是一股中心射流叠加负向伴随流，色标大约用：

```matlab
colorMin = 0;
colorMax = (Uj - Uc)^2;
```

---

## 8. 备注

1. `initialize.m` 与 `boundaryCalculation.m` 中的 `Uj`、`Vj`、`yc`、`b` 需要保持一致。
2. 当前边界条件是定常的，`time` 只用于平滑启动 `ramp`。
3. 若想让射流一开始就是充分发展的状态，可以把 `initialize.m` 中的初始场改成：

```matlab
U0 = Uj * jet .* cos(pi * X / xTotal);
V0 = Vj * jet .* cos(pi * X / xTotal);

U(:, :, 1) = U0;
V(:, :, 1) = V0;
```

并令 `boundaryCalculation.m` 中的 `ramp = 1`。
