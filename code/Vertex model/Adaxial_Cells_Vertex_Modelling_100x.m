
% 主程序入口
%clear; clc;

T1_centroid=[];
T1_angle=[];
T1_cells=[];
bottom_cell_shift=[];

% 获取当前时间，格式如 '2025-05-18_15-30-45'



for exp=1:100 
    disp(exp);
    rows =4;
    cols = 9;
    a = 1.0;
    bound=4;
    % 初始化组织结构
    [vertices, cell2verts, cellCenters,topVertices,y_top] = generateTissueWithIrregularCells(rows, cols, 1);
    
    
    
    % 
    % % ==== 精确左右 a% 范围固定比例压缩 ====
    x = vertices(:,1);
    x(x > bound ) = 0.6*(x(x >  bound )-bound)+bound;
    x(x < -bound ) = 0.6*(x(x <  -bound )+bound)-bound;
    
    vertices(:,1)=x;
    

    % a = 0.2;  % 左右各压缩20%
    % b = 0.5;  % 压缩比例为0.5
    % 
    % left_thresh  = xmin + a * xrange;
    % right_thresh = xmax - a * xrange;
    % 
    % for i = 1:length(x)
    %     xi = x(i);
    %     if xi < left_thresh
    %         ratio = (xi - xmin) / (left_thresh - xmin);
    %         vertices(i,1) = xmin + b * (xi - xmin);  % 直接压缩
    %     elseif xi > right_thresh
    %         ratio = (xmax - xi) / (xmax - right_thresh);
    %         vertices(i,1) = xmax - b * (xmax - xi);  % 直接压缩
    %     end
    % end
    
    
    centers_ori=computeCellCenters(cell2verts, vertices);
    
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
    sec_tolerance = a * 5;
    middleCells = find(abs(x_coords - x_center) < center_tolerance);
    secMiddleCells = find(abs(x_coords - x_center) < sec_tolerance);
    secMiddleCells = setdiff(secMiddleCells, middleCells );
    
    
    % topCells = getTopRowCells(cellCenters,1.5);
    % [topVertices,y_top]=getTopVertices(topCells, cell2verts,vertices);
    
    % 模拟参数
    dt = 0.01;
    steps = 250;
    KA = 3;  % 面积弹性系数
    KP = 5;
    k_boundary=0.2;
    lineTensionCoeff=0.1;
    % 开始模拟
    % 统一图像大小
   

  
    %%
    for t = 1:steps
        % 每步减小中间列细胞目标面积
        %shrinkFactor = 0.5 + 0.5 * (1 - t/steps);  % 从1逐渐变到0.5
        shrinkFactor1 = 0.98;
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
        [vertices, cell2verts,updated, updatedinfo,T1_centroid,T1_angle,T1_cells] = checkAndPerformT1(vertices, cell2verts, 0.3,T1_centroid,T1_angle,T1_cells);
     
        
        % clf;
        % plotTissue(vertices, cell2verts);
        % title(['Step ', num2str(t)]);
        % axis equal;
        % axis on;
        % 
        % xlim([-10,10]);
        % ylim([-6,6]);
        % 

        % drawnow;
        % filename = sprintf('./output%d/Vertex_T%03d.png', exp, t);
        % set(gcf, 'Units', 'inches');
        % set(gcf, 'Position', [1, 1, 5, 3]);  % 4 inch x 3 inch 图
        % 
        % xlim([-10,10]);
        % ylim([-6,6]);
        % exportgraphics(gcf, filename, 'Resolution', 300);  % 高清PNG图
        % 
        % 
        % if updated 
        %             disp('T1 transitions performed.');
        %             disp(updatedinfo);
        % end
    end
    centers_last=computeCellCenters(cell2verts, vertices);
    temp=[];
    for cellID=1:1:9
        temp=[temp;centers_last(cellID,1),centers_last(cellID,2)-centers_ori(cellID,2)];
    end
    bottom_cell_shift=[bottom_cell_shift;temp];
end   


timestamp = datestr(now, 'yyyy-mm-dd_HH-MM-SS');

% 拼接文件名
filename = [timestamp, '.mat'];

% 假设要保存的变量有 var1, var2
save(filename, 'T1_centroid', 'T1_angle', 'T1_cells','bottom_cell_shift');
    %%
    function [vertices, cell2verts, cellCenters, topEdgeVerts, avgY] = generateTissueWithIrregularCells(rows, cols, a, sx, noiseLevel)
        if nargin < 4, sx = 1.9; end
        if nargin < 5, noiseLevel = 0.5; end
    
        dx = 3/2 * a * sx;
        dy = sqrt(3) * a;
    
        vertMap = containers.Map();  % key: coordinate string -> vertex index
        vertices = [];
        v_idx = 0;
        cell2verts = {};
        cellCenters = [];
    
        for i = 0:rows-1
            for j = 0:cols-1
                cx = dx * j;
                cy = dy * i;
                if mod(j,2) == 1
                    cy = cy + dy / 2;
                end
    
                theta = (0:5)' * pi/3;
                vx = cx + sx * a * cos(theta);
                vy = cy +      a * sin(theta);
    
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
    
        vertices = vertices + noiseLevel * a * (2*rand(size(vertices)) - 1);
    
        centerShift = mean(cellCenters, 1);
        vertices = vertices - centerShift;
        cellCenters = cellCenters - centerShift;
    
        % 识别最上方的细胞
        y_coords = cellCenters(:,2);
        max_y = max(y_coords);
        tolerance = 1e-5;
        top_cell_indices = find(abs(y_coords - max_y) < tolerance);
    
        % 提取朝上的边的顶点
        topEdgeVerts = [];
        for idx = top_cell_indices'
            verts = cell2verts{idx};
            % 计算每条边的中点 y 坐标
            numVerts = length(verts);
            for k = 1:numVerts
                v1 = verts(k);
                v2 = verts(mod(k, numVerts) + 1);
                y1 = vertices(v1, 2);
                y2 = vertices(v2, 2);
                y_mid = (y1 + y2) / 2;
                if y_mid > max_y - tolerance
                    topEdgeVerts = [topEdgeVerts, v1, v2];
                end
            end
        end
    
        % 获取顶点坐标并计算平均 y 值
        topEdgeVerts = unique(topEdgeVerts);  % 去除重复的顶点索引
        topEdgeCoords = vertices(topEdgeVerts, :);
        avgY = mean(topEdgeCoords(:,2));




    end
    
    
    
    
    
    %%
    
    function cellCenters = computeCellCenters(cell2verts, vertices)
        nCells = length(cell2verts);
        cellCenters = zeros(nCells, 2);
        
        for i = 1:nCells
            vertsIdx = cell2verts{i};          % 当前细胞顶点索引
            coords = vertices(vertsIdx, :);    % 顶点坐标 (Nx2)
            cellCenters(i, :) = mean(coords, 1); % 计算质心（所有顶点x,y平均）
        end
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
            fill(poly(:,1), poly(:,2), 'w', 'EdgeColor', 'k', 'LineWidth', 2, 'FaceColor', 'none');

    
            % 计算细胞的中心点，显示细胞 ID
            center = mean(poly, 1);
            % if i<19&&i>9
            %     text(center(1), center(2), sprintf('C%d', i), ...
            %         'HorizontalAlignment', 'center', 'Color', 'r', 'FontSize', 16, 'FontWeight', 'bold');
            % end
            %  if i<19&&i>9
            %     text(center(1), center(2), sprintf('C%d', i), ...
            %         'HorizontalAlignment', 'center', 'Color', 'b', 'FontSize', 16, 'FontWeight', 'bold');
            % end
        end
    
        % 显示每个顶点的 ID
        % for v = 1:size(vertices, 1)
        %     pos = vertices(v, :);
        %     text(pos(1), pos(2), sprintf('V%d', v), ...
        %         'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', ...
        %         'Color', 'b', 'FontSize', 8);
        % end
    
        hold off;
    end
    %%
    
    function [vertices, cell2verts,updated,updatedinfo,T1_centroid,T1_angle,T1_cells] = checkAndPerformT1(vertices, cell2verts, threshold,T1_centroid,T1_angle,T1_cells)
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
    
    
                % 1. 记录原始边坐标
                originalEdge = [p1; p2];  % 2×2 矩阵，每行为一个顶点
                
                % 2. 计算方向向量
                edgeVec = p2 - p1;
                
              % 方向向量
                edgeVec = p2 - p1;
                yAxis = [0, 1];
                
                % 计算单位方向向量夹角
                cosTheta = dot(edgeVec, yAxis) / (norm(edgeVec) * norm(yAxis));
                angleRad = acos(cosTheta);  % ∈ [0, pi]
                angleDeg = rad2deg(angleRad);  % ∈ [0, 180]
    
    
    
                T1_centroid=[T1_centroid;mid];
                T1_angle=[T1_angle;angleDeg];
                T1_cells=[T1_cells;vi,vj];
    
    
    
    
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


