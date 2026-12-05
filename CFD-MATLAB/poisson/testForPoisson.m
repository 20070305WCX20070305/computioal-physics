% 考虑更换多重网格(MG)方法求解

clear; close all;

%% parameters and initialize

xTotal = 1; yTotal = 1;

Nx = 80; Ny = 80;

dx = xTotal / (Nx + 1); dy = yTotal / (Ny + 1);

colorMin = - 1.1; colorMax = 0.6; 

[U, b] = initialize(Nx, Ny, xTotal, yTotal);

maxError = 1e-4;

bNorm = norm(b(:), 2);
if bNorm == 0
    bNorm = 1;
end

fprintf("=================================================================\n");
fprintf("网格: %d %d\n", Nx, Ny);



%% 雅克比

[U, b] = initialize(Nx, Ny, xTotal, yTotal);

n = 1;
currentError = 1;

x_position = linspace(0, xTotal, Nx+2);
y_position = linspace(0, yTotal, Ny+2);

tic;

while currentError > maxError
    % 交错存储，判定当前工作区域
    if mod(n, 2) == 1
        history_index = 1;
        current_index = 2;
    else
        history_index = 2;
        current_index = 1;
    end

    U(2:end-1, 2:end-1, current_index) = ...
        (U(1:end-2, 2:end-1, history_index) + U(3:end, 2:end-1, history_index)) * dy^2 / (2 * (dx^2 + dy^2)) ...
      + (U(2:end-1, 1:end-2, history_index) + U(2:end-1, 3:end, history_index)) * dx^2 / (2 * (dx^2 + dy^2)) ...
      - b * (dx^2 * dy^2) / (2 * (dx^2 + dy^2));

    laplaceU = (U(2:end-1, 1:end-2, current_index) + U(2:end-1, 3:end, current_index) - 2 * U(2:end-1, 2:end-1, current_index)) / (dy^2) ...
        + (U(1:end-2, 2:end-1, current_index) + U(3:end, 2:end-1, current_index) - 2 * U(2:end-1, 2:end-1, current_index)) / (dx^2) ...
        - b;
    currentError = norm(laplaceU(:)) / bNorm;

    n = n + 1;
end

time3 = toc;
fprintf("迭代次数：%d\n", n);
fprintf("最终残差：%.6e\n", currentError);
fprintf("运行时间：%.4f s\n", time3);


fprintf("=================================================================\n");


%% functions

function [U, b] = initialize(Nx, Ny, xTotal, yTotal)
    x = linspace(0, xTotal, Nx);
    y = linspace(0, yTotal, Ny);

    U = zeros(Nx + 2, Ny + 2, 2);
    b = sourse(Nx, Ny, x, y);

    uInitial = boundary(Nx, Ny, x, y);
    U(:, :, 1) = uInitial;
    U(:, :, 2) = uInitial;
end

function uInitial = boundary(Nx, Ny, xPosition, yPosition)
    uLeft = yPosition .* (1 - yPosition);
    uRight = - yPosition;
    uUp = xPosition - 0.5;
    uDown = 0.5 - xPosition;

    uInitial = zeros(Nx+2, Ny+2);
    uInitial(2:end-1, 1) = uDown;
    uInitial(2:end-1, end) = uUp;
    uInitial(1, 2:end-1) = uLeft;
    uInitial(end, 2:end-1) = uRight;
end

function b = sourse(Nx, Ny, xPosition, yPosition)
    [X, Y] = ndgrid(xPosition, yPosition);
    b = 0.5*X+0.5*Y;
end