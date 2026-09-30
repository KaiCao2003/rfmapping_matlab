function egoDeg = bearing(x, y, r, hd, vsDeg)

    theta = deg2rad(vsDeg);

    targetX = r .* cos(theta);
    targetY = r .* sin(theta);

    allocBearingDeg = rad2deg(atan2(targetY - y, targetX - x));

    egoDeg = mod(allocBearingDeg - hd + 180, 360) - 180;
end
