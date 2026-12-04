function modem = constellation(family, order)
% Unit-average-energy constellation and Gray labels indexed by symbol.
family = upper(string(family));
validateattributes(order, {'numeric'}, {'scalar','integer','>=',2,'<=',64});
bits = log2(order);
assert(bits == fix(bits), 'The order must be a power of two.');
index = uint32((0:order-1).');
% Reflected binary Gray code on the PAM axis and around the PSK circle.
gray = bitxor(index, bitshift(index, -1));

switch family
    case "PAM"
        points = double(2 * double(index) - order + 1);
        labels = gray;
    case "QAM"
        side = sqrt(order);
        assert(side == fix(side), 'Use square QAM.');
        i = mod(double(index), side) + 1;
        q = floor(double(index)/side) + 1;
        axis = (1-side:2:side-1).';
        points = axis(i) + 1i * axis(q);
        % Keep the in-phase and quadrature bits in disjoint bit fields.
        labels = bitor(gray(i), bitshift(gray(q), bits/2));
    case "PSK"
        points = exp(2i*pi * double(index) / order);
        labels = gray;
    otherwise
        error('Unknown modulation family: %s', family);
end

% Pairwise bit losses let the receiver count bit errors by lookup.
distance = zeros(order, order);
different = bitxor(labels, labels.');
for bit = 1:bits
    distance = distance + double(bitget(different, bit));
end
% Normalize across equiprobable symbols. The noise model then uses Es=1.
modem = struct('family', family, 'order', order, 'bits', bits, ...
    'points', points/sqrt(mean(abs(points).^2)), 'distance', distance);
end
