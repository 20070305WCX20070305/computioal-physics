function [U, V, Pressure] = gridInitialization(Nx, Ny, velocity)
    U = zeros(Nx+2, Ny+2);
    V = zeros(Nx+2, Ny+2);
    Pressure = zeros(Nx+2, Ny+2, 2); % Poisson 方程交错存储求解更加方便

    U(:, end) = velocity;
end