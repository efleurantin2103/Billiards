function [Z, ang] = splitting_angles(Wu, Ws, maxseg)
% Crossings of two polylines and the angle (radians) between them
% Wu, Ws : 2 x m and 2 x n arrays of points (rows: r; theta)
%          A NaN column breaks a curve into separate pieces
% maxseg : segments longer than this are skipped (gaps, theta wrap-around)
Z = zeros(2,0); ang = zeros(1,0);
q = Ws(:,1:end-1);  s = Ws(:,2:end) - q;
okS = vecnorm(s) < maxseg;                 % NaN segments -> false
q = q(:,okS);  s = s(:,okS);  ns = vecnorm(s);
dU = Wu(:,2:end) - Wu(:,1:end-1);
idx = find(vecnorm(dU) < maxseg);          % only real segments
for i = idx
    p = Wu(:,i);  r = dU(:,i);  nr = norm(r);
    den = r(1)*s(2,:) - r(2)*s(1,:);
    qp1 = q(1,:) - p(1);  qp2 = q(2,:) - p(2);
    t = (qp1.*s(2,:) - qp2.*s(1,:)) ./ den;
    u = (qp1*r(2)    - qp2*r(1))    ./ den;
    hit = t >= 0 & t < 1 & u >= 0 & u < 1;
    if any(hit)
        Z   = [Z, p + r*t(hit)];                          %#ok<AGROW>
        ang = [ang, asin(abs(den(hit)) ./ (nr*ns(hit)))]; %#ok<AGROW>
    end
end
end