% 输出：U V矩阵，大小为 Nx+2, Ny+2, 2, 初始条件在第三指标的 1 位置上

function [U, V] = initialize(Nx, Ny, xTotal, yTotal)
    U = zeros(Nx + 2, Ny + 2, 2);
    V = zeros(Nx + 2, Ny + 2, 2);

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