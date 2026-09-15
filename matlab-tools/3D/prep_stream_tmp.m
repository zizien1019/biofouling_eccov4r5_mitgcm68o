function [V_n, W_n, MAG] = prep_stream(yt_v, zt_v, Vraw, Wraw, LAT, DEP, lat_scale)
% Interpolate onto regular grid, fill NaNs, then normalise.
% After normalising, V_n is divided by lat_scale to shrink the horizontal
% component, exaggerating W so streamlines are not all horizontal.
    V = griddata(yt_v, zt_v, Vraw(:), LAT, DEP, 'linear');
    W = griddata(yt_v, zt_v, Wraw(:), LAT, DEP, 'linear');
    V = fillmissing(fillmissing(V, 'linear', 1), 'linear', 2);
    W = fillmissing(fillmissing(W, 'linear', 1), 'linear', 2);
    MAG   = sqrt(V.^2 + W.^2);
    denom = sqrt(V.^2 + W.^2) + eps;
    V_n   = (V ./ denom) / lat_scale;   % shrink V after normalising → exaggerate W
    W_n   =  W ./ denom;
end
