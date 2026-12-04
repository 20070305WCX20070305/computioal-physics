% 输出两个(Nx+2, Ny+2)的边缘非空，中间全零的矩阵

function [uBoundary, vBoundary] = boundaryCalculation(Nx, Ny, xTotal, yTotal, time)
    uBoundary = zeros(Nx+2, Ny+2);
    vBoundary = zeros(Nx+2, Ny+2);
    xPosition = linspace(0, xTotal, Nx + 2);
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