
% 主程序入口
clear; clc;

rows =4;
cols = 9;
a = 1.0;

% 初始化组织结构
[vertices, cell2verts, cellCenters] = generateHexTissueWithCenters(rows, cols, 1);

% 初始化目标面积
numCells = length(cell2verts);
targetAreas = zeros(numCells, 1);
targetPeri = zeros(numCells, 1);

for i = 1:numCells
    poly = vertices(cell2verts{i}, :);
    targetAreas(i) = polyarea(poly(:,1), poly(:,2));
end

for i = 1:numCells
    poly = vertices(cell2verts{i}, :);
    targetPeri(i) = polygonPerimeter(poly);
end

% 找出中间列细胞（基于 cellCenters 的 x 坐标）
x_coords = cellCenters(:,1);
x_sorted = sort(x_coords);
x_center = x_sorted(round(end/2));
center_tolerance = a * 0.5;
sec_tolerance = a * 6;
middleCells = find(abs(x_coords - x_center) < center_tolerance);
secMiddleCells = find(abs(x_coords - x_center) < sec_tolerance);
secMiddleCells = setdiff(secMiddleCells, middleCells );


topCells = getTopRowCells(cellCenters,1.5);
[topVertices,y_top]=getTopVertices(topCells, cell2verts,vertices);

% 模拟参数
dt = 0.01;
steps = 250;
KA = 3;  % 面积弹性系数
KP = 5;
k_boundary=0.2;
lineTensionCoeff=0.1;
% 开始模拟
figure;
%%
for t = 1:200
    % 每步减小中间列细胞目标面积
    %shrinkFactor = 0.5 + 0.5 * (1 - t/steps);  % 从1逐渐变到0.5
    shrinkFactor1 = 0.97;
    shrinkFactor2 = 0.98;
    if mod(t,5)==0
        for i = middleCells'
            targetAreas(i) = targetAreas(i) * shrinkFactor1;
            targetPeri(i) = targetPeri(i) * sqrt(shrinkFactor1);
        end
        for i = secMiddleCells'
            targetAreas(i) = targetAreas(i) * shrinkFactor2;
            targetPeri(i) = targetPeri(i) * sqrt(shrinkFactor2);
        end
    end
    % 梯度下降更新顶点位置
    % 执行 T1 转换
   

    [vertices, gradm, dA,dP]= updateVerticesAreaEnergy(vertices, cell2verts, targetAreas,targetPeri, KA, KP, dt,topVertices,k_boundary,y_top,lineTensionCoeff);
    [vertices, cell2verts,updated, updatedinfo] = checkAndPerformT1(vertices, cell2verts, 0.3);
 
    % 绘图
    clf;
    plotTissue(vertices, cell2verts);
    title(['Step ', num2str(t)]);
    axis equal;
    drawnow;
    if updated 
                disp('T1 transitions performed.');
                disp(updatedinfo);
    end
end

%%



%%
function [vertices, cell2verts, cellCenters] = generateHexTissueWithCenters(rows, cols, a, sx)
    % sx: 拉伸系数，默认值为1（即不拉伸）
    if nargin < 4
        sx = 2.2; % 默认在x轴方向拉伸1.5倍
    end

    vertices = [];
    cell2verts = {};
    cellCenters = [];
    vertMap = containers.Map();

    dx = 3/2 * a * sx;           % x方向步长也要乘以 sx
    dy = sqrt(3) * a;
    v_idx = 0;

    for i = 0:rows-1
        for j = 0:cols-1
            cx = dx * j;
            cy = dy * i;
            if mod(j, 2) == 1
                cy = cy + dy / 2;
            end

            theta = (0:5)' * pi/3;
            vx = cx + sx * a * cos(theta);  % <-- 仅对 cos 分量进行 x 拉伸
            vy = cy +     a * sin(theta);   % y 坐标保持不变

            cell_verts = zeros(1, 6);
            for k = 1:6
                key = sprintf('%.5f_%.5f', vx(k), vy(k));
                if isKey(vertMap, key)
                    cell_verts(k) = vertMap(key);
                else
                    v_idx = v_idx + 1;
                    vertices(v_idx, :) = [vx(k), vy(k)];
                    vertMap(key) = v_idx;
                    cell_verts(k) = v_idx;
                end
            end
            cell2verts{end+1} = cell_verts;
            cellCenters(end+1, :) = [cx, cy];
        end
    end

    % ---------- Centering step: shift all to center around (0,0) ----------
    centerShift = mean(cellCenters, 1);  % compute geometric center
    vertices = vertices - centerShift;
    cellCenters = cellCenters - centerShift;
end


function topCellIndices = getTopRowCells(cellCenters, tolerance)
    % cellCenters: N x 2 matrix, where each row is [cx, cy] of a cell
    % tolerance: how close to max y is considered "top row" (suggest: small multiple of cell height)
    
    if nargin < 2
        tolerance = 1e-3;  % default tolerance if not provided
    end
    
    maxY = max(cellCenters(:,2));
    topCellIndices = find(abs(cellCenters(:,2) - maxY) < tolerance);
end


function [topVertices, y_top] = getTopVertices(topCellIndices, cell2verts, vertices)
    topVertices = [];  % 每个细胞一个顶点
    for i = 1:length(topCellIndices)
        cellID = topCellIndices(i);
        vIdx = cell2verts{cellID};          % 当前细胞的顶点索引
        vCoords = vertices(vIdx, :);     % 顶点坐标
        maxIdx = find(vCoords(:,2)>(max(vCoords(:,2))-0.01));    % 找到 Y 最大的顶点索引（相对）
        topVertices = [topVertices,vIdx(maxIdx)];     % 存储全局顶点索引
    end
    topVertices=unique(topVertices);
    y_top = max(vertices(topVertices,2));   % 顶点的最高 Y 值
end



function [new_vertices, grad,dA,dP] = updateVerticesAreaEnergy(vertices, cell2verts, targetAreas, targetPeri, KA, KP, dt,topVertices,k_boundary,y_top, lineTensionCoeff)
    numVerts = size(vertices,1);
    grad = zeros(numVerts, 2);
    for i = 1:length(cell2verts)
        verts = cell2verts{i};
        poly = vertices(verts, :);
        A = polyarea(poly(:,1), poly(:,2));
        Peri=polygonPerimeter(poly);
        dA = areaGradient(vertices, verts);
        dP = perimeterGradient(vertices, verts);  
        for j = 1:length(verts)
            idx = verts(j);
            grad(idx,:) = grad(idx,:) + 2 * KA * (A - targetAreas(i)) * dA(j,:);
            grad(idx,:) = grad(idx,:) + 2 * KP * (Peri - targetPeri(i)) * dP(j,:);
        end

        for i = 1:length(topVertices)
            v = topVertices(i);
            y_i = vertices(v, 2);
            dy = -2 * k_boundary * (y_top - y_i);  % ∂E/∂y
            grad(v,2) = grad(v,2) + dy;  % 只加在 Y 方向
        end



        edgeMap = containers.Map();  % 用于避免重复边
        for i = 1:length(cell2verts)
            verts = cell2verts{i};
            n = length(verts);
            for j = 1:n
                v1 = verts(j);
                v2 = verts(mod(j, n) + 1);
                key = sprintf('%d-%d', min(v1, v2), max(v1, v2));
                edgeMap(key) = [min(v1, v2), max(v1, v2)];
            end
        end

        edgeList = values(edgeMap);
        for i = 1:length(edgeList)
            edge = edgeList{i};
            vi = edge(1);
            vj = edge(2);
            xi = vertices(vi, :);
            xj = vertices(vj, :);
            dvec = xi - xj;
            dist = norm(dvec);
            if dist > 0
                f = lineTensionCoeff * dvec / dist;
                grad(vi, :) = grad(vi, :) + f;
                grad(vj, :) = grad(vj, :) - f;
            end
        end

    end

    new_vertices = vertices - dt * grad;
end

function dP = perimeterGradient(vertices, verts)
    n = length(verts);
    dP = zeros(n, 2);

    for i = 1:n
        i1 = verts(i);
        i2 = verts(mod(i,n)+1);
        p1 = vertices(i1,:);
        p2 = vertices(i2,:);
        dL = (p1 - p2) / norm(p1 - p2);  % unit vector from p2 to p1

        % Add derivative from edge (i)-(i+1)
        dP(i, :) = dP(i, :) + dL;
        
        % Add derivative from edge (i-1)-(i)
        j = mod(i-2,n)+1;
        j1 = verts(j);
        j2 = verts(i);
        q1 = vertices(j1,:);
        q2 = vertices(j2,:);
        dL_prev = (q2 - q1) / norm(q2 - q1);  % unit vector from q1 to q2
        dP(i, :) = dP(i, :) + dL_prev;
    end
end

function P = polygonPerimeter(poly)
    % poly: n x 2 array of vertex coordinates (x, y)
    % Returns the perimeter P of the polygon
    n = size(poly, 1);
    P = 0;
    for i = 1:n
        j = mod(i, n) + 1;  % index of next vertex
        P = P + norm(poly(j,:) - poly(i,:));
    end
end



function dA = areaGradient(vertices, verts)
    n = length(verts);
    dA = zeros(n,2);
    for i = 1:n
        i1 = verts(i);
        i2 = verts(mod(i,n)+1);
        xi = vertices(i1,1);
        yi = vertices(i1,2);
        xj = vertices(i2,1);
        yj = vertices(i2,2);
        dA(i,1) = 0.5 * (yj - vertices(verts(mod(i-2,n)+1),2));
        dA(i,2) = 0.5 * (vertices(verts(mod(i-2,n)+1),1) - xj);
    end
end
%%
%plotTissue(vertices, cell2verts)
function plotTissue(vertices, cell2verts)
    hold on;
    axis equal;

    % Plot each cell
    for i = 1:length(cell2verts)
        polyVerts = cell2verts{i};
        poly = vertices(polyVerts, :);
        fill(poly(:,1), poly(:,2), [0.8, 0.9, 1], 'EdgeColor', 'k');

        % 计算细胞的中心点，显示细胞 ID
        center = mean(poly, 1);
        text(center(1), center(2), sprintf('C%d', i), ...
            'HorizontalAlignment', 'center', 'Color', 'r', 'FontSize', 10, 'FontWeight', 'bold');
    end

    % 显示每个顶点的 ID
    for v = 1:size(vertices, 1)
        pos = vertices(v, :);
        text(pos(1), pos(2), sprintf('V%d', v), ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
            'Color', 'b', 'FontSize', 8);
    end

    hold off;
end
%%

function [vertices, cell2verts,updated,updatedinfo] = checkAndPerformT1(vertices, cell2verts, threshold)
    edgesChecked = containers.Map();
    updated = false;
    updatedinfo=[];
    for ci = 1:length(cell2verts)
        verts = cell2verts{ci};
        n = length(verts);
        for k = 1:n
            vi = verts(k);
            vj = verts(mod(k, n) + 1);

            key = makeEdgeKey(vi, vj);
            if isKey(edgesChecked, key)
                continue;
            end
            edgesChecked(key) = true;

            p1 = vertices(vi, :);
            p2 = vertices(vj, :);
            L = norm(p1 - p2);
            if L > threshold
                continue;
            end

            % --- Find all cells sharing this edge ---
            sharedCells = findCellsWithEdge(cell2verts, vi, vj);
            if length(sharedCells) ~= 2
                continue;  % Must be a shared edge
            end
            c1 = sharedCells(1);
            c2 = sharedCells(2);

            % --- Find adjacent vertices to vi and vj in c1 and c2 ---
            [vi_prev_c1, vj_next_c1] = getAdjacentVertices(cell2verts{c1}, vi, vj);
            [vj_prev_c2, vi_next_c2] = getAdjacentVertices(cell2verts{c2}, vj, vi);

           

            % --- Compute midpoint and offset new edge ---
            mid = (p1 + p2) / 2;
            dir = (p2 - p1) / norm(p2 - p1);
            normal = [-dir(2), dir(1)];
            offset = 0.4 * normal;

            newV1 = mid + offset;
            newV2 = mid - offset;

            idx1 = size(vertices, 1) + 1;
            idx2 = idx1 + 1;
            vertices(idx1, :) = newV1;
            vertices(idx2, :) = newV2;

            % --- Update four involved cells ---
            % c1 and c2 lose edge vi-vj and gain one of the new edges





            % --- Decide vertex assignment based on proximity ---
            center1 = mean(vertices(cell2verts{c1}, :), 1);
            center2 = mean(vertices(cell2verts{c2}, :), 1);
            
            if norm(newV1 - center1) + norm(newV2 - center2) < norm(newV2 - center1) + norm(newV1 - center2)
                v1_to_c1 = idx1;
                v2_to_c2 = idx2;
            else
                % swap
                v1_to_c1 = idx2;
                v2_to_c2 = idx1;
            end
            
            % --- Use updated assignment ---
            cell2verts{c1} = replaceEdge(cell2verts{c1}, vi, vj, v1_to_c1, vi_prev_c1);
            cell2verts{c2} = replaceEdge(cell2verts{c2}, vj, vi, v2_to_c2, vj_prev_c2);

     


            % Find c3 and c4: neighbors adjacent to vi_prev_c1 and vj_prev_c2
            c3 = findOtherCell(cell2verts, vi_prev_c1, vi, c1, c2);
            c4 = findOtherCell(cell2verts, vj_prev_c2, vj, c1, c2);
  
            
           
        if c3 > 0

            C1_C3_Vertice=intersect(cell2verts{c1}, cell2verts{c3});     
            C2_C3_Vertice=intersect(cell2verts{c2}, cell2verts{c3});     
            cell2verts{c3}=insertVertexBetween(cell2verts{c3}, C1_C3_Vertice, vi,vj, v1_to_c1, v2_to_c2);
            cell2verts{c3}=insertVertexBetween(cell2verts{c3}, C2_C3_Vertice, vi,vj, v2_to_c2, v1_to_c1);
        end




        if c4 > 0
            C1_C4_Vertice=intersect(cell2verts{c1}, cell2verts{c4}); 
            C2_C4_Vertice=intersect(cell2verts{c2}, cell2verts{c4});  
            cell2verts{c4}=insertVertexBetween(cell2verts{c4}, C1_C4_Vertice, vi,vj, v1_to_c1, v2_to_c2);
            cell2verts{c4}=insertVertexBetween(cell2verts{c4}, C2_C4_Vertice, vi,vj, v2_to_c2, v1_to_c1);
            updated = true;
            updatedinfo=[c1,c2,c3,c4,vi,vj];
            %disp('T1 transitions performed.');
            return; % Only perform one T1 per call for stability
        end


    end
    end
   
end

function [orderedNewV1, orderedNewV2] = orderConvexInsert(v_keep1, v_keep2, newV1, newV2)
    % 判断哪种插入顺序更凸（若无法形成严格凸形状，则返回更接近凸的）
    
    pts1 = [v_keep1; newV1; newV2; v_keep2];
    pts2 = [v_keep1; newV2; newV1; v_keep2];

    isConvex1 = isConvexPolygon(pts1);
    isConvex2 = isConvexPolygon(pts2);

    if isConvex1 && ~isConvex2
        orderedNewV1 = newV1;
        orderedNewV2 = newV2;
    elseif isConvex2 && ~isConvex1
        orderedNewV1 = newV2;
        orderedNewV2 = newV1;
    elseif isConvex1 && isConvex2
        len1 = totalPathLength(pts1);
        len2 = totalPathLength(pts2);
        if len1 <= len2
            orderedNewV1 = newV1;
            orderedNewV2 = newV2;
        else
            orderedNewV1 = newV2;
            orderedNewV2 = newV1;
        end
    else
        % 两种都不凸，比较哪一个“更接近凸” -> 比较角度偏差
        score1 = convexityScore(pts1);
        score2 = convexityScore(pts2);
        if score1 <= score2
            orderedNewV1 = newV1;
            orderedNewV2 = newV2;
        else
            orderedNewV1 = newV2;
            orderedNewV2 = newV1;
        end
    end
end

function isConv = isConvexPolygon(pts)
    n = size(pts, 1);
    sign_list = zeros(n, 1);
    for i = 1:n
        p0 = pts(mod(i-2,n)+1,:);
        p1 = pts(mod(i-1,n)+1,:);
        p2 = pts(i,:);
        crossZ = cross2D(p1 - p0, p2 - p1);
        sign_list(i) = sign(crossZ);
    end
    sign_list(sign_list == 0) = [];
    isConv = all(sign_list > 0) || all(sign_list < 0);
end

function score = convexityScore(pts)
    % 返回角度“非凸”程度：越小越接近凸形
    n = size(pts,1);
    score = 0;
    for i = 1:n
        p0 = pts(mod(i-2,n)+1,:);
        p1 = pts(mod(i-1,n)+1,:);
        p2 = pts(i,:);
        v1 = p0 - p1;
        v2 = p2 - p1;
        angle = acos(dot(v1,v2)/(norm(v1)*norm(v2))); % 弧度
        crossZ = cross2D(v1, v2);
        if crossZ < 0  % 凹角
            score = score + abs(pi - angle);  % 越靠近 pi 越凹
        end
    end
end

function z = cross2D(v1, v2)
    z = v1(1)*v2(2) - v1(2)*v2(1);
end

function len = totalPathLength(pts)
    len = sum(vecnorm(diff(pts), 2, 2));
end




function key = makeEdgeKey(i, j)
    key = sprintf('%d_%d', min(i,j), max(i,j));
end

function cells = findCellsWithEdge(cell2verts, vi, vj)
    cells = [];
    for ci = 1:length(cell2verts)
        verts = cell2verts{ci};
        for k = 1:length(verts)
            if verts(k) == vi && verts(mod(k, length(verts)) + 1) == vj
                cells(end+1) = ci;
            elseif verts(k) == vj && verts(mod(k, length(verts)) + 1) == vi
                cells(end+1) = ci;
            end
        end
    end
end

function [vprev, vnext] = getAdjacentVertices(cellVerts, vi, vj)
    idx = find(cellVerts == vi);
    vprev = cellVerts(mod(idx - 2, length(cellVerts)) + 1);

    idx = find(cellVerts == vj);
    vnext = cellVerts(mod(idx, length(cellVerts)) + 1);
end

function [vprev, vnext] = getAdjacentVerticesSingle(cellVerts, vi)
    idx = find(cellVerts == vi);
    vprev = cellVerts(mod(idx - 2, length(cellVerts)) + 1);

    idx = find(cellVerts == vi);
    vnext = cellVerts(mod(idx, length(cellVerts)) + 1);
end


function newVerts = replaceEdge(verts, vi, vj, newV, adjV)
    n = length(verts);
    for i = 1:n
        if verts(i) == vi && verts(mod(i, n) + 1) == vj
        
            newVerts = [verts(max([1,i-(n-2)]):i-1), newV, verts(i+ 2:end)];
            return;
        elseif verts(i) == vj && verts(mod(i, n) + 1) == vi

            newVerts = [verts(max([1,i-4]):i-1), newV, verts(i + 2:end)];
            return;
        end
    end
    newVerts = verts;
end

function cidx = findOtherCell(cell2verts, v1, v2, c1, c2)
    cidx = -1;
    for ci = 1:length(cell2verts)
        if ci == c1 || ci == c2
            continue;
        end
        verts = cell2verts{ci};
        for k = 1:length(verts)
            if verts(k) == v1 && verts(mod(k, length(verts)) + 1) == v2
                cidx = ci;
                return;
            elseif verts(k) == v2 && verts(mod(k, length(verts)) + 1) == v1
                cidx = ci;
                return;
            end
        end
    end
end

function newVerts = insertVertexBetween(verts,common_verts, vi, vj, newV,newJ)
    n = length(verts);
    flag=false;
    for i = 1:n
        if verts(i) == common_verts && (verts(mod(i, n) + 1) == vi||verts(mod(i, n) + 1) == vj)

            newVerts = [verts(max(1,i-(n-2)):i), newV,newJ, verts(i+2:end)];
            flag=true;
            return;
        end
    end
    if flag==false
        newVerts = verts;
        return;
    end
    newVerts = verts;
end