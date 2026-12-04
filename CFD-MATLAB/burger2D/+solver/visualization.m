function visualization(U, V, target_index, plot_func, time)
    tempMatrix = sqrt(U(:, :, target_index) .^ 2 + V(:, :, target_index) .^ 2);

    tempMatrix(1, 1) = tempMatrix(1, 2) + tempMatrix(2, 1) - tempMatrix(2, 2);
    tempMatrix(1, end) = tempMatrix(1, end-1) + tempMatrix(2, end) - tempMatrix(2, end-1);
    tempMatrix(end, 1) = tempMatrix(end, 2) + tempMatrix(end-1, 1) - tempMatrix(end-1, 2);
    tempMatrix(end, end) = tempMatrix(end, end-1) + tempMatrix(end-1, end) - tempMatrix(end-1, end-1);

    set(plot_func, 'CData', tempMatrix);
    title(sprintf("Current time: %f s", time));
    drawnow;
end