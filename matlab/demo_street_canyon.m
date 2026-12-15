function results = demo_street_canyon()
% Evaluate a synthetic street and a link blocked by a rectangular building.
footprint = [25 5; 41 5; 41 17; 25 17];
vertices = [footprint zeros(4,1); footprint 12 * ones(4,1)];
faces = [1 2 6; 1 6 5; 2 3 7; 2 7 6; 3 4 8; 3 8 7; 4 1 5; 4 5 8; 5 6 7; 5 7 8];
mesh = struct('vertices', vertices, 'faces', faces, 'faceGroup', ones(size(faces, 1), 1), ...
    'building_verts', struct('off_1', vertices(5:8,:)), 'group_names', "synthetic_building");
tx = [0 0 1.8];

results.LOS = LOS_of_Auto_obj_to_pl_4(struct('tx', tx, ...
    'rx', [50 0 1.8; 60 1 1.8; 70 2 1.8], 'mesh', mesh));
results.NLOS = Copy_of_Auto_obj_to_pl_4(struct('tx', tx, ...
    'rx', [50 20 1.8; 55 22 1.8; 60 25 1.8], 'mesh', mesh));

assert(~any(results.LOS.DirectBlocked) && all(results.NLOS.DirectBlocked));
assert(all(results.NLOS.PredictionBranch == "NLOS"));
assert(all(isfinite(results.LOS.ProposedModel_dB)) && all(isfinite(results.NLOS.ProposedModel_dB)));
fprintf('Synthetic LOS and NLOS checks passed (%d links).\n', height(results.LOS) + height(results.NLOS));
disp(results.LOS(:, {'ProposedModel_dB', 'DirectBlocked'}))
disp(results.NLOS(:, {'ProposedModel_dB', 'PredictionBranch'}))
end
