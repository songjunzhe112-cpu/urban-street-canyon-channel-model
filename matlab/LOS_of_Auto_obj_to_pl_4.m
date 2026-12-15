function result = LOS_of_Auto_obj_to_pl_4(config)
% Run the frozen LOS batch kernel or expose its visibility calculation.
    if isfield(config, 'scatter_only') && config.scatter_only
        [left, right] = batchLinkScatters(config.tx, config.rx, config.mesh);
        result = struct('left', left, 'right', right);
    else
        result = batchLOSPrediction(config);
    end
end

function result = batchLOSPrediction(config)
    tx = config.tx;
    rx = config.rx;
    f = 5.8e9;
    lambda = 3e8/f;
    k = 2*pi/lambda;
    n = size(rx,1);
    [~, blockers] = paper_route_blockage(tx, rx, config.mesh);
    proposed = nan(n,1); simple = proposed; gpp = proposed;
    direct = proposed; leftCount = zeros(n,1); rightCount = leftCount;
    for i = 1:n
        point = rx(i,:);
        % Preserve the antenna and interaction-point heights in the propagation distance.
        distance = norm(point-tx);
        field = 2*sqrt(15)/distance*exp(-1j*k*distance);
        direct(i) = -10*log10(lambda^2/(4*pi)*abs(field)^2/(240*pi));
        [left, right] = batchLinkScatters(tx, point, config.mesh);
        leftCount(i) = size(left,1);
        rightCount(i) = size(right,1);
        for side = ["left", "right"]
            if side == "left", points = left; else, points = right; end
            if isempty(points), continue; end
            [~, order] = sort(vecnorm(points-tx,2,2));
            points = points(order,:);
            [d, phi, D, alpha] = computeScatterParametersForRX(points, tx, point, char(side));
            field = field + computeScatterFieldForSide(d, phi, alpha, D, points, point, tx, 1, lambda, k, char(side));
        end
        proposed(i) = -10*log10(lambda^2/(4*pi)*abs(field)^2/(240*pi));
        simple(i) = computeSimplePathLoss(tx, point, left, right, 1, lambda, k, 120*pi);
        gpp(i) = compute3GPPLOSPathLoss(tx, point, f);
    end
    result = table(proposed, simple, gpp, direct, blockers > 0, leftCount, rightCount, ...
        'VariableNames', {'ProposedModel_dB', 'ModelWithoutRecursiveFields_dB', 'ThreeGPPModel_dB', ...
        'DirectPath_dB', 'DirectBlocked', 'LeftScatterCount', 'RightScatterCount'});
end

function [left, right] = batchLinkScatters(tx, rx, mesh)
    % Use the paper's original visibility filter on the current link corridor.
    points = mesh.building_verts;
    names = fieldnames(points);
    cache.building_verts = struct();
    delta = rx(1:2)-tx(1:2);
    if norm(delta) < 1e-6
        left = []; right = [];
        return;
    end
    for j = 1:numel(names)
        v = points.(names{j});
        rel = v(:,1:2)-tx(1:2);
        t = max(0, min(1, (rel*delta')/sum(delta.^2)));
        if any(vecnorm(rel-t.*delta,2,2) <= 120)
            cache.building_verts.(names{j}) = v;
        end
    end
    [left, right] = identifyDynamicVisibleBuildings(tx, rx, cache);
    if ~isempty(left), [~,i] = unique(left(:,1:2),'rows','stable'); left = left(i,:); end
    if ~isempty(right), [~,i] = unique(right(:,1:2),'rows','stable'); right = right(i,:); end
end

function Ez = compute_Ez_region_improved(E0, phi_deg, alpha_deg, rho, k, scatter_idx, side)
    phi = deg2rad(phi_deg);
    alpha = deg2rad(alpha_deg);

    phi_i = phi - alpha;
    phi_r = phi + alpha;

    Et = E0 * exp(1j * k * rho * cos(phi_i));
    Er = -E0 * exp(1j * k * rho * cos(phi_r));
    
    % 改进的衍射项计算
    term1 = (1 - 1j) / (2 * pi^2 * sqrt(k / (pi * sqrt(rho))));
    term2 = 1 / cos(phi_i / 2) - 1 / cos(phi_r / 2);
    Ed = -E0 * exp(-1j * k * rho) * term1 * term2;

    % 根据角度区域选择适当的场组合
    if alpha_deg < phi_deg && phi_deg < 180 - alpha_deg
        Ez = E0 + Ed;            % 反射区域
        region = '反射区域';
    elseif 180 - alpha_deg < phi_deg && phi_deg < 180 + alpha_deg
        Ez = Et + Er + Ed;       % 透射区域
        region = '透射区域';
    elseif 180 + alpha_deg < phi_deg && phi_deg < 270
        Ez = Ed;                 % 衍射区域
        region = '衍射区域';
    else
        warning('%s侧散射点%d: phi=%.2f°不属于有效区域，Ez置为0', side, scatter_idx, phi_deg);
        Ez = 0;
        region = '无效区域';
    end
    
    fprintf('%s侧散射点%d: %s, 衍射场贡献=%.4f%+.4fj\n', ...
        side, scatter_idx, region, real(Ez), imag(Ez));
end

function F = fresnel_integral_improved(X)
    % 使用更精确的Fresnel积分近似
    if X < 0
        X_abs = -X;
        sign = -1;
    else
        X_abs = X;
        sign = 1;
    end
    
    if X_abs < 1e-6
        F = sqrt(pi * X_abs) * exp(1j * (pi/4));
    else
        % 使用更精确的近似公式
        F = sqrt(pi * X_abs) * exp(1j * (pi/4 + X_abs)) * ...
            (1 - 1j/(4*X_abs) + 3/(32*X_abs^2));
    end
    
    F = sign * F;
end

function side = pointSideRelativeToLine(lineStart, lineEnd, point)
    % 判断点相对于直线的哪一侧
    % 返回值 >0: 右侧, <0: 左侧, =0: 在直线上
    
    v1 = lineEnd - lineStart;
    v2 = point - lineStart;
    crossProduct = v1(1)*v2(2) - v1(2)*v2(1);
    side = sign(crossProduct);
end

function foot = pointToLineProjection(lineStart, lineEnd, point)
    % 计算点到直线的垂足
    
    % 线段向量
    lineVec = lineEnd - lineStart;
    lineLengthSq = sum(lineVec.^2);
    
    % 如果线段长度为零，返回起点
    if lineLengthSq == 0
        foot = lineStart;
        return;
    end
    
    % 计算投影比例
    t = max(0, min(1, dot(point - lineStart, lineVec) / lineLengthSq));
    
    % 计算垂足坐标
    foot = lineStart + t * lineVec;
end

function blocked = isLineSegmentBlocked(lineStart, lineEnd, blockingVerts)
    % 检查线段是否被阻挡建筑物的连线遮挡
    
    blocked = false;
    
    % 如果阻挡建筑物只有一个顶点，无法形成连线，直接返回
    if size(blockingVerts, 1) < 2
        return;
    end
    
    % 检查线段是否与阻挡建筑物的任何一条边相交
    for i = 1:size(blockingVerts, 1)-1
        for j = i+1:size(blockingVerts, 1)
            edgeStart = blockingVerts(i, [1, 2]);
            edgeEnd = blockingVerts(j, [1, 2]);
            
            if doLinesIntersect(lineStart, lineEnd, edgeStart, edgeEnd)
                blocked = true;
                return;
            end
        end
    end
end

function intersect = doLinesIntersect(p1, p2, p3, p4)
    % 检查两条线段是否相交
    
    % 计算方向向量
    d1 = p2 - p1;
    d2 = p4 - p3;
    
    % 计算分母
    denominator = d1(1)*d2(2) - d1(2)*d2(1);
    
    % 如果分母为0，则线段平行或共线
    if abs(denominator) < 1e-10
        intersect = false;
        return;
    end
    
    % 计算参数t和u
    t = ((p3(1)-p1(1))*d2(2) - (p3(2)-p1(2))*d2(1)) / denominator;
    u = -((p3(1)-p1(1))*d1(2) - (p3(2)-p1(2))*d1(1)) / denominator;
    
    % 检查交点是否在线段上
    intersect = (t >= 0 && t <= 1 && u >= 0 && u <= 1);
end

function dist = pointToLineDistance(lineStart, lineEnd, point)
    % 计算点到线段的距离
    
    % 线段向量
    lineVec = lineEnd - lineStart;
    lineLengthSq = sum(lineVec.^2);
    
    % 如果线段长度为零，返回点到起点的距离
    if lineLengthSq == 0
        dist = norm(point - lineStart);
        return;
    end
    
    % 计算投影比例
    t = dot(point - lineStart, lineVec) / lineLengthSq;
    
    if t < 0
        % 点在线段起点外侧
        dist = norm(point - lineStart);
    elseif t > 1
        % 点在线段终点外侧
        dist = norm(point - lineEnd);
    else
        % 点在线段上
        projection = lineStart + t * lineVec;
        dist = norm(point - projection);
    end
end

function PL_simple = computeSimplePathLoss(tx, rx_point, left_points, right_points, Pt, lambda, k, eta_0)
    % 简化模型：只考虑最后一个散射点，不考虑递归电场
    
    % 计算直射场
    d_direct = norm(rx_point([1,2]) - tx([1,2]));
    E_direct = (2 * sqrt(15 * Pt)) / d_direct * exp(-1j * k * d_direct);
    
    % 分别处理左右侧的最后一个散射点
    E_left_simple = 0;
    E_right_simple = 0;
    
    % 左侧最后一个散射点
    if ~isempty(left_points)
        last_left_point = left_points(end, [1,2]);
        d_to_scatter = norm(last_left_point - tx([1,2]));
        d_to_rx = norm(rx_point([1,2]) - last_left_point);
        
        % 计算从TX到最后一个散射点的直接场
        E_to_scatter = (2 * sqrt(15 * Pt)) / d_to_scatter * exp(-1j * k * d_to_scatter);
        
        % 计算从最后一个散射点到RX的衍射场
        E_left_simple = computeScatterToRX_DiffractionField(E_to_scatter, d_to_scatter, d_to_scatter, d_to_rx, d_to_rx, 90, 90, lambda, k, 'left_simple');
    end
    
    % 右侧最后一个散射点
    if ~isempty(right_points)
        last_right_point = right_points(end, [1,2]);
        d_to_scatter = norm(last_right_point - tx([1,2]));
        d_to_rx = norm(rx_point([1,2]) - last_right_point);
        
        % 计算从TX到最后一个散射点的直接场
        E_to_scatter = (2 * sqrt(15 * Pt)) / d_to_scatter * exp(-1j * k * d_to_scatter);
        
        % 计算从最后一个散射点到RX的衍射场
        E_right_simple = computeScatterToRX_DiffractionField(E_to_scatter, d_to_scatter, d_to_scatter, d_to_rx, d_to_rx, 90, 90, lambda, k, 'right_simple');
    end
    
    % 总电场叠加
    E_total_simple = E_direct + E_left_simple + E_right_simple;
    
    % 计算接收功率和路径损耗
    P_r_simple = (lambda^2 / (4 * pi)) * (abs(E_total_simple)^2 / (2 * eta_0));
    if P_r_simple > 0
        PL_simple = -10*log10(P_r_simple/Pt);
    else
        PL_simple = inf;
    end
    
    fprintf('简化模型: E_direct=%.4f%+.4fj, E_left=%.4f%+.4fj, E_right=%.4f%+.4fj, PL=%.2f dB\n', ...
        real(E_direct), imag(E_direct), real(E_left_simple), imag(E_left_simple), ...
        real(E_right_simple), imag(E_right_simple), PL_simple);
end

function PL_3gpp = compute3GPPLOSPathLoss(tx, rx, f_c)
    % 计算 3D 距离
    d3D = norm(tx - rx);
    
    PL_mean = 32.4 + 20 * log10(d3D) + 20 * log10(f_c/1e9);

    % independent shadow sample (in dB)
    X = 5 * randn();

    PL_3gpp = PL_mean + X;
end

function E_total_side = computeScatterFieldForSide(d, phi, alpha, D, scatter_points, rx_point, tx, Pt, lambda, k, side)
    % 计算单侧散射路径在RX点的总电场
    
    n = length(d);
    if n == 0
        E_total_side = 0; % 没有散射点，电场为0
        return;
    end
    
    % 递归计算到最后一个散射点的电场
    [E_total] = compute_recursive_E_LOS_modified(n, d, phi, alpha, Pt, k, D, side);
    E_total_n = E_total(end);
    d_n = d(end);
    
    fprintf('%s侧递归计算完成: %d个散射点, 最后一个散射点电场=%.4f%+.4fj\n', ...
        side, n, real(E_total_n), imag(E_total_n));
    
    % 计算最后一个散射点到RX的衍射场
    last_scatter = scatter_points(end, [1,2]);
    
    % 计算衍射参数
    D1 = d_n; % TX到最后一个散射点的距离
    D2 = norm(rx_point([1,2]) - last_scatter); % 最后一个散射点到RX点的距离
    r2 = D2;
    
    % 计算夹角
    incident_vec = last_scatter - tx([1,2]);
    incident_dir = incident_vec / norm(incident_vec);
    scatter_vec = rx_point([1,2]) - last_scatter;
    scatter_dir = scatter_vec / norm(scatter_vec);
    theta_deg = acosd(dot(incident_dir, scatter_dir));
    
    alpha_deg = 90; % 假设楔角为90度
    
    fprintf('%s侧衍射参数: D1=%.2fm, D2=%.2fm, theta=%.1f°\n', side, D1, D2, theta_deg);
    
    % 计算衍射场
    E_diffracted = computeScatterToRX_DiffractionField(E_total_n, d_n, D1, D2, r2, alpha_deg, theta_deg, lambda, k, side);
    % E_total_side = E_total_n;
    E_total_side = E_diffracted;
end

function E_diffracted = computeScatterToRX_DiffractionField(E_total_n, d_n, D1, D2, r2, alpha_deg, theta_deg, lambda, k, side)
    % 计算从最后一个散射点到RX的衍射电场
    
    % 计算幅度系数
    A_I = sqrt(d_n / (D2 * (d_n + D2)));
    
    % 计算衍射系数 D_s^(I)
    alpha = deg2rad(alpha_deg);
    L_I = D2 / (1 + D2 / D1);
    X5 = 2 * k * L_I * sin(alpha / 2)^2;
    F_X5 = fresnel_integral_improved(X5);
    D_s_I = (-exp(-1j * pi / 4)) / (2 * sqrt(2 * pi * k)) * ...
        (F_X5 / sin(alpha / 2) - 1 / cos(alpha / 2));
    
    % 计算衍射电场：只使用term_I
    E_diffracted = E_total_n * D_s_I * A_I * exp(-1j * k * D2);
    
    fprintf('%s侧衍射场: A_I=%.4f, D_s_I=%.4f%+.4fj, E_diffracted=%.4f%+.4fj\n', ...
        side, A_I, real(D_s_I), imag(D_s_I), real(E_diffracted), imag(E_diffracted));
end

function [E_total] = compute_recursive_E_LOS_modified(n, d, phi_deg, alpha_deg, Pt, k, D, side)
    % 修改后的LOS情况递归电场计算
    
    E = zeros(1, n);
    E_total = zeros(1, n);
    
    % 第一个段：TX到第一个散射点的直接场
    E(1) = (2 * sqrt(15 * Pt)) / d(1) * exp(-1j * k * d(1));
    E_total(1) = E(1);
    
    for i = 2:n
        % 当前段的直接场（从TX到当前点）
        E(i) = (2 * sqrt(15 * Pt)) / d(i) * exp(-1j * k * d(i));
        
        % 前一段的总场
        E_prev = E_total(i - 1);
        
        phi_i = phi_deg(i);
        alpha_i = alpha_deg(i-1);
        
        % 计算衍射场
        Ez = compute_Ez_region_improved(E_prev, phi_i, alpha_i, D(i-1), k, i, side);
        
        % 总电场 = 直接场 + 衍射场
        E_total(i) = E(i) + Ez;
        
        fprintf('%s侧散射点%d: E_direct=%.4f%+.4fj, E_diff=%.4f%+.4fj, E_total=%.4f%+.4fj\n', ...
            side, i, real(E(i)), imag(E(i)), real(Ez), imag(Ez), real(E_total(i)), imag(E_total(i)));
    end
end

function [left_points, right_points] = identifyDynamicVisibleBuildings(tx, rx_point, building_cache)
    % 对于给定的TX和RX点，只在预筛后的轨迹走廊建筑缓存中识别可见建筑物顶点。
    
    p0 = [tx(1), tx(2)];   % XZ - TX点
    p1 = [rx_point(1), rx_point(2)];   % XZ - RX点
    lineVec = p1 - p0;
    lineLen = norm(lineVec);
    if lineLen < 1e-6
        left_points = [];
        right_points = [];
        return;
    end
    lineDir = lineVec / lineLen;

    % 存储当前TX->RX线段附近建筑物的可见顶点
    building_verts = struct();
    cached_building_verts = building_cache.building_verts;
    cached_names = fieldnames(cached_building_verts);
    
    % 第一步：在预筛缓存中识别当前TX->RX线段范围内的建筑物顶点
    for g = 1:length(cached_names)
        field_name = cached_names{g};
        cachedVerts = cached_building_verts.(field_name);
        if isempty(cachedVerts)
            continue;
        end

        vertsXZ = cachedVerts(:, [1 2]);
        tVals = ((vertsXZ - p0) * lineDir') / lineLen;
        validIdx = find(tVals >= 0 & tVals <= 1);
        if isempty(validIdx)
            continue;
        end

        gVerts = cachedVerts(validIdx, :);

        if ~isempty(gVerts)
            % 去重，按坐标唯一
            [~, ia] = unique(round(gVerts,6),'rows');
            gVertsUnique = gVerts(ia,:);

            % 只保留最高一层
            maxY = max(gVertsUnique(:,3));
            topVerts = gVertsUnique(abs(gVertsUnique(:,3) - maxY) < 1e-6, :);

            % 按到TX->RX直线的垂直距离筛选
            nVerts = size(topVerts,1);
            if nVerts > 0
                vertsXZ = topVerts(:,[1 2]);
                proj = (vertsXZ - p0) * lineDir';
                closestPt = p0 + proj .* lineDir;
                dists = sqrt(sum((vertsXZ - closestPt).^2,2));

                if nVerts >= 3 && nVerts <= 4
                    [~, idxSort] = sort(dists);
                    topVerts = topVerts(idxSort(1:2),:);   % 保留两个最近
                elseif nVerts == 2
                    [~, idxMin] = min(dists);
                    topVerts = topVerts(idxMin,:);        % 保留一个最近
                end
            end

            building_verts.(field_name) = topVerts;
        end
    end

    % 第二步：筛选可见建筑物（考虑遮挡关系）
    buildingNames = fieldnames(building_verts);
    if isempty(buildingNames)
        left_points = [];
        right_points = [];
        return;
    end
    
    % 分离左右两侧的建筑物
    [leftBuildings, rightBuildings] = separateBuildingsBySide_Dynamic(building_verts, tx, rx_point);
    
    % 处理左侧建筑物
    visibleLeft = processSideBuildings_Dynamic(leftBuildings, building_verts, tx, rx_point, 'left');
    
    % 处理右侧建筑物
    visibleRight = processSideBuildings_Dynamic(rightBuildings, building_verts, tx, rx_point, 'right');
    
    % 提取可见建筑物的顶点
    left_points = extractVisiblePoints(visibleLeft, building_verts);
    right_points = extractVisiblePoints(visibleRight, building_verts);
    
    fprintf('动态识别: 左侧%d个建筑物(%d个点), 右侧%d个建筑物(%d个点)\n', ...
        length(visibleLeft), size(left_points,1), length(visibleRight), size(right_points,1));
end

function [leftBuildings, rightBuildings] = separateBuildingsBySide_Dynamic(building_verts, tx, rx_point)
    leftBuildings = {};
    rightBuildings = {};
    
    buildingNames = fieldnames(building_verts);
    
    for i = 1:length(buildingNames)
        name = buildingNames{i};
        verts = building_verts.(name);
        
        if isempty(verts)
            continue;
        end
        
        % 计算建筑物中心点
        center = mean(verts(:, [1, 2]), 1);
        
        % 判断建筑物在TX->RX线段的哪一侧
        side = pointSideRelativeToLine([tx(1), tx(2)], [rx_point(1), rx_point(2)], center);
        
        if side < 0
            rightBuildings{end+1} = name;
        elseif side > 0
            leftBuildings{end+1} = name;
        else
            rightBuildings{end+1} = name;
        end
    end
end

function visibleBuildings = processSideBuildings_Dynamic(buildingNames, building_verts, tx, rx_point, sideName)
    if isempty(buildingNames)
        visibleBuildings = {};
        return;
    end
    
    % 创建建筑物结构数组
    buildings = struct('name', {}, 'verts', {}, 'distance', {}, 'center', {});
    
    for i = 1:length(buildingNames)
        name = buildingNames{i};
        verts = building_verts.(name);
        
        if isempty(verts)
            continue;
        end
        
        % 计算建筑物中心点
        center = mean(verts(:, [1, 2]), 1);
        
        % 计算建筑物到TX->RX线段的垂直距离
        dist = pointToLineDistance([tx(1), tx(2)], [rx_point(1), rx_point(2)], center);
        
        % 添加到建筑物数组
        buildings(end+1).name = name;
        buildings(end).verts = verts;
        buildings(end).distance = dist;
        buildings(end).center = center;
    end
    
    % 按距离排序（从近到远）
    if ~isempty(buildings)
        [~, idx] = sort([buildings.distance]);
        buildings = buildings(idx);
    end
    
    % 筛选可见建筑物
    visibleBuildings = {};
    occlusionDetected = false;
    
    for i = 1:length(buildings)
        currentBuilding = buildings(i);
        
        if occlusionDetected
            % fprintf('动态识别 %s侧: 建筑物 %s 被遮挡\n', sideName, currentBuilding.name);
            continue;
        end
        
        isVisible = true;
        
        % 检查当前建筑物是否被之前的建筑物遮挡
        for j = 1:length(visibleBuildings)
            blockingBuildingName = visibleBuildings{j};
            blockingVerts = building_verts.(blockingBuildingName);
            
            for k = 1:size(currentBuilding.verts, 1)
                vert = currentBuilding.verts(k, [1, 2]);
                foot = pointToLineProjection([tx(1), tx(2)], [rx_point(1), rx_point(2)], vert);
                
                if isLineSegmentBlocked(vert, foot, blockingVerts)
                    isVisible = false;
                    break;
                end
            end
            
            if ~isVisible
                break;
            end
        end
        
        if isVisible
            visibleBuildings{end+1} = currentBuilding.name;
            % fprintf('动态识别 %s侧: 建筑物 %s 可见 (距离: %.2f)\n', sideName, currentBuilding.name, currentBuilding.distance);
        else
            occlusionDetected = true;
            % fprintf('动态识别 %s侧: 建筑物 %s 被遮挡，后续建筑物也将被遮挡\n', sideName, currentBuilding.name);
        end
    end
end

function points = extractVisiblePoints(visibleBuildings, building_verts)
    points = [];
    for i = 1:length(visibleBuildings)
        name = visibleBuildings{i};
        if isfield(building_verts, name)
            verts = building_verts.(name);
            points = [points; verts];
        end
    end
    
    % 去重
    if ~isempty(points)
        points = unique(round(points, 6), 'rows');
    end
end

function [d_vec, phi_vec, D_adj, alpha_adj] = computeScatterParametersForRX(points, tx, rx_point, side)
    if isempty(points)
        d_vec = [];
        phi_vec = [];
        D_adj = [];
        alpha_adj = [];
        return;
    end
    
    % 按到TX的距离排序
    distances = vecnorm(points(:, [1, 2]) - tx([1, 2]), 2, 2);
    [~, sort_idx] = sort(distances);
    points = points(sort_idx, :);
    
    % 参考线是TX->RX
    ref_vec = rx_point([1,2]) - tx([1,2]);
    ref_dir = ref_vec / norm(ref_vec);
    
    M = size(points, 1);
    d_vec = zeros(1, M);
    phi_vec = zeros(1, M);
    
    for i = 1:M
        s = points(i, :);
        d = norm(s - tx);
        v = (s([1,2]) - tx([1,2]));
        phi = acosd(dot(v, ref_dir) / (norm(v) * norm(ref_dir)));
        d_vec(i) = d;
        phi_vec(i) = phi;
    end
    
    % 计算相邻距离和角度
    D_adj = zeros(1, max(0, M-1));
    alpha_adj = zeros(1, max(0, M-1));
    
    for i = 1:(M-1)
        p1 = points(i, [1,2]); 
        p2 = points(i+1, [1,2]);
        D_adj(i) = norm(points(i+1,:) - points(i,:));
        seg_vec = p2 - p1;
        alpha_adj(i) = acosd(dot(seg_vec, ref_dir) / (norm(seg_vec) * norm(ref_dir)));
    end
    
    fprintf('%s侧散射点参数: %d 个点\n', side, M);
end
