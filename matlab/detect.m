function index = detect(modem, equalized)
% Nearest-point detection with the same indexing as constellation.m.
order = modem.order;
switch modem.family
    case "PAM"
        % Round to a lattice index and clip points outside the outer thresholds.
        step = real(modem.points(2)-modem.points(1));
        index = 1 + min(order-1, max(0, round((real(equalized)-real(modem.points(1)))/step)));
    case "QAM"
        % Slice I and Q independently; I is the fastest-varying symbol index.
        side = sqrt(order);
        offset = modem.points(1);
        step = real(modem.points(2)-offset);
        i = min(side-1, max(0, round((real(equalized)-real(offset))/step)));
        q = min(side-1, max(0, round((imag(equalized)-imag(offset))/step)));
        index = 1 + i + side*q;
    case "PSK"
        % Round the phase to a sector center and wrap negative sectors.
        index = 1 + mod(round(angle(equalized) * order/(2*pi)), order);
end
end
