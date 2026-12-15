function results = run_paper_routes(inputDir, outputDir, antennaHeight)
% Predict route path loss from local metric coordinates and triangle meshes.
if nargin < 3, antennaHeight = 1.8; end
if ~isfolder(outputDir), mkdir(outputDir); end
routeTable = readtable(fullfile(inputDir, 'user_annotated_routes.csv'), 'TextType', 'string');
rng(0, 'twister'); % Match the original batch runner's 3GPP baseline seed.
for route = ["LOS", "NLOS"]
    rows = sortrows(routeTable(routeTable.route == route, :), 'rx_index');
    assert(~isempty(rows) && all(rows.rx_index == (1:height(rows))'), ...
        'Expected consecutive Rx indices for %s.', route);
    assert(all(rows.tx_x == rows.tx_x(1) & rows.tx_y == rows.tx_y(1)), ...
        'Expected a fixed transmitter for %s.', route);
    tx = [rows.tx_x(1), rows.tx_y(1), antennaHeight];
    rx = [rows.rx_x, rows.rx_y, repmat(antennaHeight, height(rows), 1)];
    config = struct('tx', tx, 'rx', rx, 'mesh', load_mesh(inputDir, route));
    if route == "LOS"
        prediction = LOS_of_Auto_obj_to_pl_4(config);
    else
        prediction = Copy_of_Auto_obj_to_pl_4(config);
    end
    results.(char(route)) = [rows, prediction];
    writetable(results.(char(route)), fullfile(outputDir, route + "_paper_predictions.csv"));
end
end

function mesh = load_mesh(inputDir, route)
index = jsondecode(fileread(fullfile(inputDir, "paper_buildings_" + route + ".json")));
[fid, message] = fopen(fullfile(inputDir, "paper_triangles_" + route + ".bin"), 'rb', 'ieee-le');
assert(fid ~= -1, '%s', message);
cleanup = onCleanup(@() fclose(fid));
vertices = fread(fid, [3, Inf], 'single=>double')';
counts = [index.face_count];
assert(size(vertices, 1) == 3 * sum(counts), 'Mesh does not match the building index.');
mesh.vertices = vertices;
mesh.faces = reshape(1:size(vertices, 1), 3, [])';
mesh.faceGroup = repelem((1:numel(index))', counts(:));
mesh.building_verts = struct();
offset = 0;
for k = 1:numel(counts)
    v = vertices(offset+(1:3*counts(k)), :);
    top = v(abs(v(:,3)-max(v(:,3))) < 1e-4, :);
    mesh.building_verts.(sprintf('off_%d', k)) = unique(round(top, 5), 'rows');
    offset = offset + 3*counts(k);
end
mesh.group_names = string({index.building});
end
