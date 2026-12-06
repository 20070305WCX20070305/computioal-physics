function plotLive(U, V, plotFunction, plotMode, currentTime, timeTotal);
    if plotMode ~= "close"
        [A, message] = distribution(U, V, plotMode);
        set(plotFunction, 'CData', A);
        title(sprintf("%s\n运行时间: %f / %f", message, currentTime, timeTotal));
        drawnow;
    end
end

function [A, message] = distribution(U, V, plotMode)
    if plotMode == "U"
        A = U;
        message = "X 方向速度分布";
    elseif plotMode == "V"
        A = V;
        message = "Y 方向速度分布";
    elseif plotMode == "UV"
        A = sqrt(U.^2 + V.^2);
        message = "空间速率分布";
    else
        error(sprintf("输入模式错误: %s", plotMode));
    end
end