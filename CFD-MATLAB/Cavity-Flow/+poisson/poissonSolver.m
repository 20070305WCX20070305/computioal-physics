function pressureNew = poissonSolver(pressure, b, dx, dy, workingPrecession)

    pressure = repmat(pressure, 1, 1, 2);

    % 更新 pressure，pressure (Nx+2, Ny+2, 2), 更新以后第三指标应该赋值成一样的   
    bNorm = norm(b(:));
    if bNorm == 0
        bNorm = 1;
    end

    currentError = 1;
    n = 1;  

    while currentError > workingPrecession 
        % 交错存储，确定当前工作区
        if mod(n, 2) == 1
            currentIndex = 2;
            historyIndex = 1;
        else
            currentIndex = 1;
            historyIndex = 2;
        end

        pressure(2:end-1, 2:end-1, currentIndex) =  ...
            (pressure(1:end-2, 2:end-1, historyIndex) + pressure(3:end, 2:end-1, historyIndex)) * dy^2 / (2 * (dx^2 + dy^2)) ...
          + (pressure(2:end-1, 1:end-2, historyIndex) + pressure(2:end-1, 3:end, historyIndex)) * dx^2 / (2 * (dx^2 + dy^2)) ...
          - b * (dx^2 * dy^2) / (2 * (dx^2 + dy^2));

        pressure(:, end, currentIndex) = 0;
        pressure(:, 1, currentIndex) = pressure(:, 2, currentIndex);
        pressure(1, :, currentIndex) = pressure(2, :, currentIndex);
        pressure(end, :, currentIndex) = pressure(end-1, :, currentIndex);
    

        n = n + 1;
        LaplacePressure = (pressure(2:end-1, 1:end-2, currentIndex) + pressure(2:end-1, 3:end, currentIndex) - 2 * pressure(2:end-1, 2:end-1, currentIndex)) / (dy^2) ...
        + (pressure(1:end-2, 2:end-1, currentIndex) + pressure(3:end, 2:end-1, currentIndex) - 2 * pressure(2:end-1, 2:end-1, currentIndex)) / (dx^2) - b;

        currentError = norm(LaplacePressure(:)) / bNorm;
    end

    if mod(n, 2) == 0
        currentIndex = 2;
        historyIndex = 1;
    else
        currentIndex = 1;
        historyIndex = 2;
    end

    pressureNew = pressure(:, :, currentIndex);
end