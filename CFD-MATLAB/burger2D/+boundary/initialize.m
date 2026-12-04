% 输出：U V矩阵，大小为 Nx+2, Ny+2, 2, 初始条件在第三指标的 1 位置上

function [U, V] = initialize(Nx, Ny, xTotal, yTotal)
    U = zeros(Nx + 2, Ny + 2, 2);
    V = zeros(Nx + 2, Ny + 2, 2);

    [U_boundary, V_boundary] = boundary.boundaryCalculation(Nx, Ny, xTotal, yTotal, 0);

    xPosition = linspace(0, xTotal, Nx + 2); 
    yPosition = linspace(0, yTotal, Ny + 2);

    [X, Y] = ndgrid(xPosition, yPosition);

    U0 = 0;
    V0 = 0;

    U(:, :, 1) = U_boundary + U0;
    V(:, :, 1) = V_boundary + V0;

end