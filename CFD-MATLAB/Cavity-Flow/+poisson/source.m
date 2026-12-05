function b = source(dudx, dudy, dvdx, dvdy, rho)
    b = - rho * (...
        + dudx .^2 + 2 * dudy .* dvdx + dvdy .^2 );
end