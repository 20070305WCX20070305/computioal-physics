% 输出两个(Nx+2, Ny+2)的边缘非空，中间全零的矩阵

function [uBoundary, vBoundary] = boundaryCalculation(Nx, Ny, xTotal, yTotal, time)
    uBoundary = zeros(Nx+2, Ny+2);
    vBoundary = zeros(Nx+2, Ny+2);
    xPosition = linspace(0, xTotal, Nx + 2);
    yPosition = linspace(0, yTotal, Ny + 2);

    time_coff = (1 - exp(- time / 0.5));
    uBoundary(1, 2:end-1) = 1 * time_coff;
    uBoundary(end, 2:end-1) = 1 * time_coff;
    uBoundary(2:end-1, 1) = -2 * time_coff;
    uBoundary(2:end-1, end) = -1 * time_coff;

    vBoundary(1, 2:end-1) = 1 * time_coff;
    vBoundary(end, 2:end-1) = 1 * time_coff;
    vBoundary(2:end-1, 1) = -1 * time_coff;
    vBoundary(2:end-1, end) = 1 * time_coff; 
end