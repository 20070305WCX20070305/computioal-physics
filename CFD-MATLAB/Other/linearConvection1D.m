clc; clear; close all;

%% 初始参数
xTotal = 2; tTotal = 2;
Nx = 1000; Nt = 1000; delta_x = xTotal / (Nx - 1); delta_t = tTotal / (Nt - 1);

left_x = 0; right_x = 0; velocity = 1;

%% 矩阵构造
x_position = linspace(0, 2, Nx);
x0 = (2 - x_position) .* x_position; 

t0 = zeros(Nt, 1);
[x, t] = ndgrid(x0, t0);

%% 迭代求解
x(1, :) = motion(tTotal, Nt);
for n = 2:Nt
    x(2:end, n) = x(2:end, n-1) - (velocity * delta_t / delta_x) * (x(2:end, n-1) - x(1:end-1, n-1));
end

%% 绘图

figure("Color", "w");
h = plot(x_position, x(:, 1), "LineWidth", 1.5);
xlim([0, 2]);
ylim([min(x(:)), max(x(:))]);
xlabel('x'); ylabel('u'); grid on;

for n = 1:Nt
    set(h, 'YData', x(:, n));
    title(sprintf('t-index = %d / %d', n, Nt));
    drawnow;
    pause(0.01);
end

%% 边界运动函数

function x = motion(tTotal, Nt)
    x = sin(linspace(0, 2 * pi, Nt)) * 0.5 + 1; % Example motion function
end
