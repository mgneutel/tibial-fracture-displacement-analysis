%% Tibial Fracture Displacement Estimation via Watershed & Contour Analysis
clear; clc; close all;

% 1. Read grayscale X-ray image
img_path = '03_lower-leg-diaphyseal-spiral-fractures.jpg';
imagem_original = imread(img_path);
if ndims(imagem_original) == 3
    imagem_original = rgb2gray(imagem_original);
end

figure('Name', 'Original Image');
imshow(imagem_original);
title('Original X-Ray Image');

% 2. Preprocessing: Median filtering (3x3) + CLAHE contrast enhancement
imagem_filtrada = medfilt2(imagem_original, [3 3]);
imagem_contrastada = adapthisteq(imagem_filtrada, 'ClipLimit', 0.02, 'NumTiles', [8 8]);

% Compare thresholding / binarization methods
figure('Name', 'Binarization Comparison');

bw1 = imbinarize(imagem_filtrada); % Otsu
subplot(2, 3, 1); imshow(bw1); title('Otsu (imbinarize)');

bw2 = imagem_filtrada > 60;
subplot(2, 3, 2); imshow(bw2); title('Manual Threshold > 60');

bw3 = imagem_filtrada > 90;
subplot(2, 3, 3); imshow(bw3); title('Manual Threshold > 90');

bw4 = imagem_filtrada > 120;
subplot(2, 3, 4); imshow(bw4); title('Manual Threshold > 120');

heq = histeq(imagem_filtrada);
bw5 = imbinarize(heq);
subplot(2, 3, 5); imshow(bw5); title('histeq + Otsu');

adapt = adapthisteq(imagem_filtrada, 'NumTiles', [2 2]);
bw6 = imbinarize(adapt);
subplot(2, 3, 6); imshow(bw6); title('adapthisteq + Otsu');

% Selected manual threshold (> 120)
imagem_binarizada = imagem_filtrada > 120;
figure('Name', 'Selected Binarization');
imshow(imagem_binarizada);
title('Binarized Bone Mask (Intensity > 120)');

% 3. Watershed segmentation with extended-minima marker imposition
D = -bwdist(~imagem_binarizada);
D(~imagem_binarizada) = -Inf;
mask = imextendedmin(D, 10);
D2 = imimposemin(D, mask);
Lwatershed = watershed(D2);

imagem_segmentada = imagem_binarizada;
imagem_segmentada(Lwatershed == 0) = 0;

% 4. Region analysis & anatomical ROI filtering
[imagem_labelizada, num] = bwlabel(imagem_segmentada);
props = regionprops(imagem_labelizada, 'BoundingBox', 'Area');

yMin = 1200; yMax = 1700;
xMin = 450;  xMax = 800;
fragmentos_validos = [];

for i = 1:num
    bb = props(i).BoundingBox;
    x = bb(1); y = bb(2); w = bb(3); h = bb(4);
    if (y + h > yMin && y < yMax) && (x + w > xMin && x < xMax)
        fragmentos_validos = [fragmentos_validos; i]; %#ok<AGROW>
    end
end

if length(fragmentos_validos) < 2
    error('Fewer than two valid bone fragments were found inside the ROI.');
end

areas = [props(fragmentos_validos).Area];
[~, ordem] = sort(areas, 'descend');
idx_dir = fragmentos_validos(ordem(1));
idx_esq = fragmentos_validos(ordem(2));

mascara_dir = ismember(imagem_labelizada, idx_dir);
mascara_esq = ismember(imagem_labelizada, idx_esq);

% Overlay the two main fragments on the original image
mascara_final = mascara_dir | mascara_esq;
rotulo_final = bwlabel(mascara_final);

figure('Name', 'Main Fracture Fragments');
imshow(imagem_original); hold on;
h = imshow(label2rgb(rotulo_final, 'jet', 'k', 'shuffle'));
set(h, 'AlphaData', 0.4);
title('Main Fragments Overlay (Fracture Zone)');

% 5. Contour extraction and vertical filtering within fracture zone
cont_dir = bwboundaries(mascara_dir); pontos_dir = cont_dir{1};
cont_esq = bwboundaries(mascara_esq); pontos_esq = cont_esq{1};

pontos_dir = pontos_dir(pontos_dir(:, 1) > yMin & pontos_dir(:, 1) < yMax, :);
pontos_esq = pontos_esq(pontos_esq(:, 1) > yMin & pontos_esq(:, 1) < yMax, :);

figure('Name', 'ROI and Extracted Contours');
imshow(imagem_original); hold on;
x_rect = [xMin xMax xMax xMin xMin];
y_rect = [yMin yMin yMax yMax yMin];
h1 = plot(x_rect, y_rect, '--', 'Color', [1.0 0.6 0.2], 'LineWidth', 2);
h2 = plot(pontos_esq(:, 2), pontos_esq(:, 1), '.', 'Color', [1.0 0.4 0.6], 'MarkerSize', 8);
h3 = plot(pontos_dir(:, 2), pontos_dir(:, 1), '.', 'Color', [0.4 0.6 1.0], 'MarkerSize', 8);
legend([h1 h2 h3], {'Fracture ROI', 'Left Fragment Contour', 'Right Fragment Contour'});
title('Fracture ROI and Fragment Contours');

% 6. Reference horizontal coordinates around y_ref = 1450
y_ref = 1450;
cand_esq = pontos_esq(abs(pontos_esq(:, 1) - y_ref) <= 2, :);
cand_dir = pontos_dir(abs(pontos_dir(:, 1) - y_ref) <= 2, :);

if isempty(cand_esq) || isempty(cand_dir)
    error('No contour points found near reference height y_ref = %d.', y_ref);
end

x_esq_fixo = min(cand_esq(:, 2));
x_dir_fixo = min(cand_dir(:, 2));

% 7. Multi-row automated displacement measurement (y = 1250:2:1500)
alturas = 1250:2:1500;
tol_y = 2;
tol_x = 3;
distancias = [];
p1s = [];
p2s = [];

for y = alturas
    cand_esq_y = pontos_esq(abs(pontos_esq(:, 1) - y) <= tol_y, :);
    cand_esq_y = cand_esq_y(abs(cand_esq_y(:, 2) - x_esq_fixo) <= tol_x, :);
    if isempty(cand_esq_y), continue; end
    [~, idx1] = min(abs(cand_esq_y(:, 2) - x_esq_fixo));
    p2 = cand_esq_y(idx1, :); p2(1) = y;

    cand_dir_y = pontos_dir(abs(pontos_dir(:, 1) - y) <= tol_y, :);
    cand_dir_y = cand_dir_y(abs(cand_dir_y(:, 2) - x_dir_fixo) <= tol_x, :);
    if isempty(cand_dir_y), continue; end
    [~, idx2] = min(abs(cand_dir_y(:, 2) - x_dir_fixo));
    p1 = cand_dir_y(idx2, :); p1(1) = y;

    distancias(end + 1) = norm(p1 - p2); %#ok<AGROW>
    p1s = [p1s; p1]; %#ok<AGROW>
    p2s = [p2s; p2]; %#ok<AGROW>
end

if isempty(distancias)
    error('No valid point pairs were matched along the specified height range.');
end

% 8. Summary statistics & comparison with manual measurement (ginput)
media_dist = mean(distancias);
desvio_dist = std(distancias);

figure('Name', 'Automated vs Manual Displacement');
subplot(1, 2, 1); imshow(imagem_original); hold on;
for i = 1:length(distancias)
    line([p1s(i, 2), p2s(i, 2)], [p1s(i, 1), p2s(i, 1)], 'Color', [0.2 0.7 1.0], 'LineWidth', 1.5);
end
title(sprintf('Auto Displacement: %.2f ± %.2f px', media_dist, desvio_dist));

subplot(1, 2, 2); imshow(imagem_original);
title('Select 2 points manually (ginput)');
[x_man, y_man] = ginput(2);
hold on;
line(x_man, y_man, 'Color', 'm', 'LineWidth', 2);
dist_manual = norm([x_man(1) - x_man(2), y_man(1) - y_man(2)]);
title(sprintf('Manual Displacement: %.2f px', dist_manual));

rel_error = abs(dist_manual - media_dist) / dist_manual * 100;
fprintf('Manual: %.2f px | Auto: %.2f ± %.2f px | Relative Error: %.2f%%\n', ...
    dist_manual, media_dist, desvio_dist, rel_error);