function [U, V] = stepForward(U, V, current_index, next_index, dx, dy, dt, nu)

    % 自适应正负的导数
    [U_gradient_x, V_gradient_x, U_gradient_y, V_gradient_y] = solver.autoGradient(U, V, dx, dy, current_index);

    % 更新 next_index 位置的数据值

    uCenter = U(2:end-1, 2:end-1, current_index);
    uleft = U(1:end-2, 2:end-1, current_index);
    uright = U(3:end, 2:end-1, current_index);
    uup = U(2:end-1, 3:end, current_index);
    udown = U(2:end-1, 1:end-2, current_index);

    vCenter = V(2:end-1, 2:end-1, current_index);
    vleft = V(1:end-2, 2:end-1, current_index);
    vright = V(3:end, 2:end-1, current_index);
    vup = V(2:end-1, 3:end, current_index);
    vdown = V(2:end-1, 1:end-2, current_index);

    U(2:end-1, 2:end-1, next_index) = uCenter - dt*( ...
        uCenter .* U_gradient_x + vCenter .* U_gradient_y ...
    ) + nu * dt * ( ...
        (uright - 2*uCenter + uleft) / dx^2 + (uup -2*uCenter + udown) / dy^2 ...
    );

    V(2:end-1, 2:end-1, next_index) = vCenter - dt*( ...
        uCenter .* V_gradient_x + vCenter .* V_gradient_y ...
    ) + nu * dt * ( ...
        (vright - 2*vCenter + vleft) / dx^2 + (vup -2*vCenter + vdown) / dy^2 ...
    );

end