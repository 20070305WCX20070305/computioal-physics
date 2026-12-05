% 考虑更换多重网格(MG)方法求解

clc; clear; close all;

%% parameters and initialize

xTotal = 1; yTotal = 1;

Nx = 500; Ny = 500;

dx = xTotal / (Nx + 1); dy = yTotal / (Ny + 1);

colorMin = - 1.1; colorMax = 0.6; 

[U, b] = initialize(Nx, Ny, xTotal, yTotal);

maxError = 1e-5;

%% 逐步松弛，伪彩色图显示动态过程

n = 1;
currentError = 1;

x_position = linspace(0, xTotal, Nx+2);
y_position = linspace(0, yTotal, Ny+2);

figure(1);
plot_func = imagesc(x_position, y_position, U(:, :, 1));
clim([colorMin, colorMax]);
colormap("hot");
colorbar;
axis image tight;

while currentError > maxError
    % 交错存储，判定当前工作区域
    if mod(n, 2) == 1
        history_index = 1;
        current_index = 2;
    else
        history_index = 2;
        current_index = 1;
    end

    for k = 2:Nx+1
        U(k, 2:end-1, current_index) = ...
            (U(k-1, 2:end-1, history_index) + U(k+1, 2:end-1, history_index)) * dy^2 / (2 * (dx^2 + dy^2)) ...
          + (U(k, 1:end-2, history_index) + U(k, 3:end, history_index)) * dx^2 / (2 * (dx^2 + dy^2)) ...
          - b(k-1, :) * (dx^2 * dy^2) / (2 * (dx^2 + dy^2));
    end

    for k = 2:Ny+1
        U(2:end-1, k, current_index) = ...
            (U(1:end-2, k, history_index) + U(3:end, k, history_index)) * dy^2 / (2 * (dx^2 + dy^2)) ...
          + (U(2:end-1, k - 1, history_index) + U(2:end-1, k + 1, history_index)) * dx^2 / (2 * (dx^2 + dy^2)) ...
          - b(:, k-1) * (dx^2 * dy^2) / (2 * (dx^2 + dy^2));
    end
    
    deltaMatrix = abs(U(:, :, 1) - U(:, :, 2));
    currentError = max(deltaMatrix(:));

    if (mod(n, 10) == 0)
        fprintf("%d         %f\n", n, currentError);
    end

    if mod(n, 5) == 0
        set(plot_func, 'CData', U(:, :, current_index));
        title(sprintf("迭代次数：%d "), n);
        drawnow;
    end

    n = n + 1;
end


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
    b = zeros(Nx, Ny);
end