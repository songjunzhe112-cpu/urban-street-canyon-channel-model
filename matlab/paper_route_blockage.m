function [breakpoints, groupIndex] = paper_route_blockage(tx, rx, mesh)
% First interior intersection with a building triangle on each direct link.
v = mesh.vertices;
v0 = v(mesh.faces(:,1), :);
e1 = v(mesh.faces(:,2), :) - v0;
e2 = v(mesh.faces(:,3), :) - v0;
origin = tx - v0;
q = cross(origin, e1, 2);
breakpoints = nan(size(rx));
groupIndex = zeros(size(rx,1), 1);
for k = 1:size(rx,1)
    direction = rx(k,:) - tx;
    p = cross(repmat(direction, size(e2,1), 1), e2, 2);
    det = sum(e1 .* p, 2);
    ids = find(abs(det) > 1e-9);
    u = sum(origin(ids,:) .* p(ids,:), 2) ./ det(ids);
    b = (q(ids,:) * direction') ./ det(ids);
    t = sum(e2(ids,:) .* q(ids,:), 2) ./ det(ids);
    good = find(u >= -1e-8 & b >= -1e-8 & u+b <= 1+1e-8 & t > 1e-6 & t < 1-1e-6);
    if ~isempty(good)
        [fraction, i] = min(t(good));
        face = ids(good(i));
        breakpoints(k,:) = tx + fraction * direction;
        groupIndex(k) = mesh.faceGroup(face);
    end
end
end
