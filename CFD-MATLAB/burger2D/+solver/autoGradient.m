function [U_gradient_x, V_gradient_x, U_gradient_y, V_gradient_y] = autoGradient(U, V, dx, dy, current_index)
    
    % 生成前向差分结果与后向差分结果
    dudx_positive = (U(2:end-1, 2:end-1, current_index) - U(1:end-2, 2:end-1, current_index)) / dx;
    dudx_nagtive = (U(3:end, 2:end-1, current_index) - U(2:end-1, 2:end-1, current_index)) / dx;

    dudy_positive = (U(2:end-1, 2:end-1, current_index) - U(2:end-1, 1:end-2, current_index)) / dy;
    dudy_nagtive = (U(2:end-1, 3:end, current_index) - U(2:end-1, 2:end-1, current_index)) / dy;

    dvdx_positive = (V(2:end-1, 2:end-1, current_index) - V(1:end-2, 2:end-1, current_index)) / dx;
    dvdx_nagtive = (V(3:end, 2:end-1, current_index) - V(2:end-1, 2:end-1, current_index)) / dx;

    dvdy_positive = (V(2:end-1, 2:end-1, current_index) - V(2:end-1, 1:end-2, current_index)) / dy;
    dvdy_nagtive = (V(2:end-1, 3:end, current_index) - V(2:end-1, 2:end-1, current_index)) / dy;

    % 生成前向差分与后向差分的判断逻辑
    [index1, index2] = size(U(2:end-1, 2:end-1, current_index));
    uBoolPositive = (U(2:end-1, 2:end-1, current_index) >= 0);
    uBoolNagtive = ones(index1, index2) - uBoolPositive;

    vBoolPositive = (V(2:end-1, 2:end-1, current_index) >= 0);
    vBoolNagtive = ones(index1, index2) - vBoolPositive;

    % 线性组合得到自适应的导数

    U_gradient_x = dudx_positive .* uBoolPositive + dudx_nagtive .* uBoolNagtive;
    U_gradient_y = dudy_positive .* vBoolPositive + dudy_nagtive .* vBoolNagtive;
    V_gradient_x = dvdx_positive .* uBoolPositive + dvdx_nagtive .* uBoolNagtive;
    V_gradient_y = dvdy_positive .* vBoolPositive + dvdy_nagtive .* vBoolNagtive;
end