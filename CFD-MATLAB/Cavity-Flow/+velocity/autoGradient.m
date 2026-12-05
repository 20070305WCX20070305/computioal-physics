% 输入：速度场, (Nx+2, Ny+2)
% 输出：速度梯度，(Nx, Ny)

function [partialUx, partialUy, partialVx, partialVy] = autoGradient(U, V, dx, dy)

    % 生成前向差分结果与后向差分结果
    dudx_positive = (U(2:end-1, 2:end-1) - U(1:end-2, 2:end-1)) / dx;
    dudx_nagtive = (U(3:end, 2:end-1) - U(2:end-1, 2:end-1)) / dx;

    dudy_positive = (U(2:end-1, 2:end-1) - U(2:end-1, 1:end-2)) / dy;
    dudy_nagtive = (U(2:end-1, 3:end) - U(2:end-1, 2:end-1)) / dy;

    dvdx_positive = (V(2:end-1, 2:end-1) - V(1:end-2, 2:end-1)) / dx;
    dvdx_nagtive = (V(3:end, 2:end-1) - V(2:end-1, 2:end-1)) / dx;

    dvdy_positive = (V(2:end-1, 2:end-1) - V(2:end-1, 1:end-2)) / dy;
    dvdy_nagtive = (V(2:end-1, 3:end) - V(2:end-1, 2:end-1)) / dy;

    % 生成前向差分与后向差分的判断逻辑
    [index1, index2] = size(U(2:end-1, 2:end-1));
    uBoolPositive = (U(2:end-1, 2:end-1) >= 0);
    uBoolNagtive = ones(index1, index2) - uBoolPositive;

    vBoolPositive = (V(2:end-1, 2:end-1) >= 0);
    vBoolNagtive = ones(index1, index2) - vBoolPositive;

    % 线性组合得到自适应的导数

    partialUx = dudx_positive .* uBoolPositive + dudx_nagtive .* uBoolNagtive;
    partialUy = dudy_positive .* vBoolPositive + dudy_nagtive .* vBoolNagtive;
    partialVx = dvdx_positive .* uBoolPositive + dvdx_nagtive .* uBoolNagtive;
    partialVy = dvdy_positive .* vBoolPositive + dvdy_nagtive .* vBoolNagtive;
end