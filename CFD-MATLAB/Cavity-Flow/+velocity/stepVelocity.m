function [U, V] = stepVelocity(U, V, partialUx, partialUy, partialVx, partialVy, Pressure, dx, dy, dt, rho, nu)
    partialPx = (Pressure(3:end, 2:end-1) - Pressure(1:end-2, 2:end-1)) / (2 * dx);
    partialPy = (Pressure(2:end-1, 3:end) - Pressure(2:end-1, 1:end-2)) / (2 * dy);

    LapalceU = (U(1:end-2, 2:end-1) + U(3:end, 2:end-1) - 2 * U(2:end-1, 2:end-1)) / (dx ^ 2) + ...
               (U(2:end-1, 1:end-2) + U(2:end-1, 3:end) - 2 * U(2:end-1, 2:end-1)) / (dy ^ 2);

    LapalceV = (V(1:end-2, 2:end-1) + V(3:end, 2:end-1) - 2 * V(2:end-1, 2:end-1)) / (dx ^ 2) + ...
               (V(2:end-1, 1:end-2) + V(2:end-1, 3:end) - 2 * V(2:end-1, 2:end-1)) / (dy ^ 2);

    copyU = U;

    U(2:end-1, 2:end-1) = U(2:end-1, 2:end-1) - (dt) * U(2:end-1, 2:end-1) .* partialUx ...
                    - (dt) * V(2:end-1, 2:end-1) .* partialUy - dt * (1 / rho) * partialPx +  dt * nu * LapalceU;
    
    V(2:end-1, 2:end-1) = V(2:end-1, 2:end-1) - (dt) * copyU(2:end-1, 2:end-1) .* partialVx ...
                    - (dt) * V(2:end-1, 2:end-1) .* partialVy - dt * (1 / rho) * partialPy + dt * nu * LapalceV;
end