function [nodes, weights] = gauss_legendre(order)
% Gauss-Legendre quadrature on [0,1], computed by Golub-Welsch.
persistent cache
if isempty(cache)
    cache = cell(1, 128);
end
if isempty(cache{order})
    j = 1:order-1;
    offDiagonal = j ./ sqrt(4*j.^2-1);
    [vectors, values] = eig(diag(offDiagonal,1) + diag(offDiagonal,-1), 'vector');
    [values, permutation] = sort(values);
    cache{order} = {(values+1)/2, vectors(1,permutation).'.^2};
end
nodes = cache{order}{1};
weights = cache{order}{2};
end
