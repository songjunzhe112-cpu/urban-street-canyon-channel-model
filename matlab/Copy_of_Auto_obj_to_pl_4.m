function result = Copy_of_Auto_obj_to_pl_4(config)
% Run the frozen NLOS batch kernel.
    result = batchNLOSPrediction(config);
end

function result = batchNLOSPrediction(config)
    tx = config.tx;
    rx = config.rx;
    mesh = config.mesh;
    f = 5.8e9;
    n = size(rx,1);
    [hits, blockers] = paper_route_blockage(tx, rx, mesh);
    proposed = nan(n,1); simple = proposed; gpp = proposed; direct = proposed;
    leftCount = zeros(n,1); rightCount = leftCount;
    bp = nan(n,3); building = strings(n,1);
    branch = repmat("NLOS",n,1);
    clearLinks = blockers == 0;
    if any(clearLinks)
        los = LOS_of_Auto_obj_to_pl_4(struct('tx', tx, 'rx', rx(clearLinks,:), 'mesh', mesh));
        proposed(clearLinks) = los.ProposedModel_dB;
        simple(clearLinks) = los.ModelWithoutRecursiveFields_dB;
        direct(clearLinks) = los.DirectPath_dB;
        leftCount(clearLinks) = los.LeftScatterCount;
        rightCount(clearLinks) = los.RightScatterCount;
        branch(clearLinks) = "LOS fallback";
    end
    for i = 1:n
        point = rx(i,:);
        gpp(i) = compute_3GPP_PathLoss(tx, point, f);
        if clearLinks(i), continue; end
        building(i) = mesh.group_names(blockers(i));
        bp(i,:) = batchBreakpointCorner(tx, point, hits(i,:), mesh, blockers(i));
        if any(~isfinite(bp(i,:)))
            branch(i) = "no suitable corner";
            continue;
        end
        before = LOS_of_Auto_obj_to_pl_4(struct('tx', tx, 'rx', bp(i,:), 'mesh', mesh, 'scatter_only', true));
        after = LOS_of_Auto_obj_to_pl_4(struct('tx', bp(i,:), 'rx', point, 'mesh', mesh, 'scatter_only', true));
        % The legacy NLOS model uses only the left-side post-breakpoint candidates.
        secondary = after.left;
        ref = bp(i,1:2) - tx(1:2);
        next = point(1:2) - bp(i,1:2);
        D2 = norm(point - bp(i,:));
        angle = batchAngle(ref, next);
        r2 = D2 + 100;
        theta = angle;
        if ~isempty(secondary)
            vectors = secondary(:,1:2) - bp(i,1:2);
            lengths = vecnorm(secondary-bp(i,:),2,2) + vecnorm(point-secondary,2,2);
            lengths(vecnorm(vectors,2,2) < 1e-4) = Inf;
            [candidate,j] = min(lengths);
            if isfinite(candidate)
                r2 = candidate;
                theta = batchAngle(ref, vectors(j,:));
            end
        end
        % Keep angles off the exact singularities of the legacy UTD expression.
        if abs(theta-angle) < 1e-5, theta = angle + 1e-5; end
        if abs(theta+angle-180) < 1e-5, theta = 180-angle + 1e-5; end
        params = struct('D2', D2, 'alpha_deg', angle, 'r2', r2, 'theta_deg', theta, ...
            'Pt', 1, 'lambda', 3e8/f);
        leftCount(i) = size(before.left,1);
        rightCount(i) = size(before.right,1);
        plLeft = batchNLOSSide(params, before.left, tx, bp(i,:), 'left', false);
        plRight = batchNLOSSide(params, before.right, tx, bp(i,:), 'right', false);
        proposed(i) = -10*log10(10^(-plLeft/10)+10^(-plRight/10));
        simple(i) = batchNLOSSide(params, before.left, tx, bp(i,:), 'left', true);
    end
    result = table(proposed, simple, gpp, direct, blockers > 0, leftCount, rightCount, ...
        branch, building, bp(:,1), bp(:,2), bp(:,3), ...
        'VariableNames', {'ProposedModel_dB', 'ModelWithoutRecursiveFields_dB', 'ThreeGPPModel_dB', ...
        'DirectPath_dB', 'DirectBlocked', 'LeftScatterCount', 'RightScatterCount', ...
        'PredictionBranch', 'BlockingBuilding', 'Breakpoint_X', 'Breakpoint_Y', 'Breakpoint_Z'});
end

function angle = batchAngle(a,b)
    angle = acosd(max(-1,min(1,dot(a,b)/(norm(a)*norm(b)))));
end

function bp = batchBreakpointCorner(tx, rx, hit, mesh, group)
    % The wall intersection identifies the building, and its nearest
    % off-axis footprint corner gives the corner angle required by UTD.
    faces = mesh.faces(mesh.faceGroup == group,:);
    xy = unique(round(mesh.vertices(faces(:),1:2), 4), 'rows');
    bp = [NaN NaN NaN];
    if size(xy,1) < 3 || rank(xy - xy(1,:)) < 2, return; end
    hull_ids = convhull(xy);
    corners = xy(hull_ids(1:end-1),:);
    delta = rx(1:2)-tx(1:2);
    rel = corners-tx(1:2);
    offset = abs(delta(1)*rel(:,2)-delta(2)*rel(:,1))/norm(delta);
    distances = vecnorm(corners-hit(1:2),2,2);
    distances(offset < .5) = Inf;
    [distance,i] = min(distances);
    if isfinite(distance)
        % Use a real roof-edge vertex at the selected footprint corner.
        building_vertices = mesh.vertices(faces(:),:);
        at_corner = vecnorm(building_vertices(:,1:2)-corners(i,:),2,2) < 1e-3;
        candidates = building_vertices(at_corner,:);
        if isempty(candidates), return; end
        [~, top_id] = max(candidates(:,3));
        bp = candidates(top_id,:);
    end
end

function pl = batchNLOSSide(params, points, tx, bp, side, simplified)
    if ~isempty(points)
        [~, order] = sort(vecnorm(points-tx,2,2));
        points = points(order,:);
    end
    [params.d, params.phi, params.D, params.alpha] = computeScatterParameters(points, tx, bp, side);
    params.n = numel(params.d);
    params.D1 = norm(bp-tx);
    if params.n > 0, params.D1 = params.d(end); end
    if simplified
        pl = predict_Simple_PathLoss(params, side);
    else
        pl = predict_PathLoss_fromParams_side(params, side);
    end
end

function [d_vec, phi_vec, D_adj, alpha_adj] = computeScatterParameters(points, tx, bp, side)
    if isempty(points)
        d_vec = [];
        phi_vec = [];
        D_adj = [];
        alpha_adj = [];
        return;
    end
    
    % 按到TX的距离排序（使用XY平面）
    distances = vecnorm(points - tx, 2, 2);
    [~, sort_idx] = sort(distances);
    points = points(sort_idx, :);
    
    % LOS参考线是TX->BP（使用X,Y坐标）
    ref_vec = bp([1,2]) - tx([1,2]);
    ref_dir = ref_vec / norm(ref_vec);
    
    M = size(points, 1);
    d_vec = zeros(1, M);
    phi_vec = zeros(1, M);
    
    for i = 1:M
        s = points(i, :);
        d = norm(s - tx); % 3D Tx-to-interaction distance
        v = (s([1,2]) - tx([1,2]));
        phi = acosd(dot(v, ref_dir) / (norm(v) * norm(ref_dir)));
        d_vec(i) = d;
        phi_vec(i) = phi;
    end
    
    % 计算相邻距离D和相邻段角度alpha
    D_adj = zeros(1, max(0, M-1));
    alpha_adj = zeros(1, max(0, M-1));
    
    for i = 1:(M-1)
        p1 = points(i, [1,2]); 
        p2 = points(i+1, [1,2]);
        D_adj(i) = norm(points(i+1,:) - points(i,:));
        seg_vec = p2 - p1;
        alpha_adj(i) = acosd(dot(seg_vec, ref_dir) / (norm(seg_vec) * norm(ref_dir)));
    end
    
    fprintf('%s散射点参数计算完成: %d 个点\n', side, M);
end

function PL_dB = predict_Simple_PathLoss(params, side)
    % 参数解包
    n       = params.n;
    d       = params.d;
    Pt      = params.Pt;
    lambda  = params.lambda;
    k       = 2*pi/lambda;

    % 最后一段参数
    D1        = params.D1;
    D2        = params.D2;
    r2        = params.r2;
    alpha_deg = params.alpha_deg;
    theta_deg = params.theta_deg;

    fprintf('=== %s侧简化路径损耗计算（不考虑递归电场）===\n', side);
    
    % ===== 简化模型：只考虑直接路径和衍射 =====
    if n > 0
        % 使用最后一个散射点的电场（不考虑递归）
        E_direct = (2 * sqrt(15 * Pt)) / d(end) * exp(-1j * k * d(end));
        d_n = d(end);
    else
        % 如果没有散射点，使用自由空间传播
        E_direct = (2 * sqrt(15 * Pt)) / D1 * exp(-1j * k * D1);
        d_n = D1;
    end

    % ===== 计算最终场与接收功率（使用相同的衍射计算） =====
    [E_final, P_r] = compute_Efinal_Pr_improved(E_direct, d_n, D1, D2, r2, ...
                                               alpha_deg, theta_deg, lambda, k, side);

    % ===== 路径损耗 =====
    PL_dB = -10*log10(P_r/Pt);
    fprintf('%s侧简化路径损耗: %.2f dB\n\n', side, PL_dB);
end

function PL_dB = compute_3GPP_PathLoss(tx, rx, f_c)
    % 计算 3D 距离
    d3D = norm(tx - rx);
    
    PL_mean = 38.77 + 16.7 * log10(d3D) + 20 * log10(f_c/1e9);

    % independent shadow sample (in dB)
    X = 4 * randn();

    PL_dB = PL_mean + X;
end

function PL_dB = predict_PathLoss_fromParams_side(params, side)
    % 参数解包
    n       = params.n;
    d       = params.d;
    D       = params.D;
    phi     = params.phi;
    alpha   = params.alpha;
    Pt      = params.Pt;
    lambda  = params.lambda;
    k       = 2*pi/lambda;

    % 最后一段参数
    D1        = params.D1;
    D2        = params.D2;
    r2        = params.r2;
    alpha_deg = params.alpha_deg;
    theta_deg = params.theta_deg;

    fprintf('=== %s侧路径损耗计算 ===\n', side);
    fprintf('散射点数量: %d\n', n);
    fprintf('距离参数 d: %s\n', mat2str(d, 2));
    
    % ===== 递归计算电场 =====
    if n > 0
        [E_total_all] = compute_recursive_E_improved(n, d, phi, alpha, Pt, k, D, side);
        E_total_n = E_total_all(end);
        d_n = d(end);
        
        fprintf('%s侧最终电场: %.4f %+.4fj\n', side, real(E_total_n), imag(E_total_n));
    else
        % 如果没有散射点，使用自由空间传播
        E_total_n = (2 * sqrt(15 * Pt)) / D1 * exp(-1j * k * D1);
        d_n = D1;
        fprintf('%s侧使用自由空间传播\n', side);
    end

    % ===== 计算最终场与接收功率 =====
    [E_final, P_r] = compute_Efinal_Pr_improved(E_total_n, d_n, D1, D2, r2, ...
                                               alpha_deg, theta_deg, lambda, k, side);

    % ===== 路径损耗 =====
    PL_dB = -10*log10(P_r/Pt);
    fprintf('%s侧路径损耗: %.2f dB\n\n', side, PL_dB);
end

function [E_total] = compute_recursive_E_improved(n, d, phi_deg, alpha_deg, Pt, k, D, side)
    E = zeros(1, n);
    E_total = zeros(1, n);
    
    % 第一个段：直接场
    E(1) = (2 * sqrt(15 * Pt)) / d(1) * exp(-1j * k * d(1));
    E_total(1) = E(1);
    
    fprintf('%s侧 - 散射点1: 距离=%.2fm, 电场=%.4f%+.4fj\n', ...
        side, d(1), real(E(1)), imag(E(1)));

    for i = 2:n
        % 当前段的直接场
        E(i) = (2 * sqrt(15 * Pt)) / d(i) * exp(-1j * k * d(i));
        
        % 前一段的总场
        E_prev = E_total(i - 1);
        phi_i = phi_deg(i);
        alpha_i = alpha_deg(i-1); % 注意：alpha对应的是前一段到当前段的楔角
        
        % 计算衍射场
        Ez = compute_Ez_region_improved(E_prev, phi_i, alpha_i, D(i-1), k, i, side);
        E_total(i) = E(i) + Ez;
        
        fprintf('%s侧 - 散射点%d: 直接场=%.4f%+.4fj, 衍射场=%.4f%+.4fj, 总场=%.4f%+.4fj\n', ...
            side, i, real(E(i)), imag(E(i)), real(Ez), imag(Ez), real(E_total(i)), imag(E_total(i)));
    end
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

function [E_final, P_r] = compute_Efinal_Pr_improved(E_total_n, d_n, D1, D2, r2, alpha_deg, theta_deg, lambda, k, side)
    R_HV = -1;
    eta_0 = 120 * pi;

    % 计算幅度系数
    A_I = sqrt(d_n / (D2 * (d_n + D2)));
    A_II = sqrt(d_n / (r2 * (d_n + r2)));

    % 计算衍射系数 D_s^(I)
    alpha = deg2rad(alpha_deg);
    L_I = D2 / (1 + D2 / D1);
    X5 = 2 * k * L_I * sin(alpha / 2)^2;
    F_X5 = fresnel_integral_improved(X5);
    D_s_I = (-exp(-1j * pi / 4)) / (2 * sqrt(2 * pi * k)) * ...
        (F_X5 / sin(alpha / 2) - 1 / cos(alpha / 2));

    % 计算衍射系数 D_s^(II)
    theta = deg2rad(theta_deg);
    L_II = r2 / (1 + r2 / D1);
    X1 = 2 * k * L_II * sin((theta - alpha) / 2)^2;
    X2 = 2 * k * L_II * cos((theta + alpha) / 2)^2;
    F_X1 = fresnel_integral_improved(X1);
    F_X2 = fresnel_integral_improved(X2);
    D_s_II = (-exp(-1j * pi / 4)) / (2 * sqrt(2 * pi * k)) * ...
        ((F_X1 / -sin((theta - alpha)/2)) - (F_X2 / -cos((theta + alpha)/2)));

    % 计算最终电场
    term_I = E_total_n * D_s_I * A_I * exp(-1j * k * D2);
    term_II = R_HV * E_total_n * D_s_II * A_II * exp(-1j * k * r2);
    E_final = term_I + term_II;

    % 计算接收功率
    P_r = (lambda^2 / (4 * pi)) * (abs(E_final)^2 / (2 * eta_0));
    
    fprintf('%s侧最终场计算:\n', side);
    fprintf('  term_I=%.4f%+.4fj, term_II=%.4f%+.4fj\n', ...
        real(term_I), imag(term_I), real(term_II), imag(term_II));
    fprintf('  E_final=%.4f%+.4fj, |E_final|=%.4f\n', ...
        real(E_final), imag(E_final), abs(E_final));
    fprintf('  接收功率P_r=%.4f W\n', P_r);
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
