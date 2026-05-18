function track = track_builder(P)
% TRACK_BUILDER  Построение модели трассы Московский Автодром
%
% ╔══════════════════════════════════════════════════════════════════╗
% ║  МОДУЛЬ 4: ТРАССА — Moscow Raceway (4070 м, 13 поворотов)      ║
% ╚══════════════════════════════════════════════════════════════════╝
%
% ВХОДНЫЕ ПАРАМЕТРЫ:
%   P — структура из input_params()
%
% ВЫХОДНЫЕ ПАРАМЕТРЫ:
%   track.s          — дистанция [м], вектор N×1
%   track.curvature  — кривизна [1/м], положительная = поворот влево
%   track.elevation  — высота [м]
%   track.grade      — уклон [рад]
%   track.width      — ширина трассы [м]
%   track.sector     — номер сектора (1/2/3)
%   track.length     — длина круга [м]
%   track.n_corners  — количество поворотов
%   track.name       — название трассы
%
% ИСТОЧНИКИ:
%   [1] Bertolazzi E., Frego M., "G1 fitting with clothoids", 2018
%   [2] Kapania N.R. et al., "A sequential two-step algorithm", 2019
%   [3] Максимов Р.О., Труды НАМИ, 2025

fprintf('\n=== Track Builder: %s ===\n', P.track.name);

%% ================================================================
%%  ПОПЫТКА ЗАГРУЗКИ CSV-ДАННЫХ ТРАССЫ
%%  Формат CSV: x_m, y_m, w_tr_right_m, w_tr_left_m
%% ================================================================
csv_file = P.track.file;
track_loaded = false;

if exist(csv_file, 'file')
    try
        data = dlmread(csv_file, ',', 1, 0);  % пропустить заголовок
        if size(data, 2) >= 2
            x_raw = data(:, 1);   % координата X [м]
            y_raw = data(:, 2);   % координата Y [м]

            % Ширина трассы из CSV (если есть)
            if size(data, 2) >= 4
                w_right = data(:, 3);
                w_left  = data(:, 4);
                w_raw   = w_right + w_left;  % полная ширина [м]
            else
                w_raw = ones(length(x_raw), 1) * 12.0;
            end

            % ── Вычисление дистанции (arc length) ──────────────────
            dx = diff(x_raw);
            dy = diff(y_raw);
            ds_seg = sqrt(dx.^2 + dy.^2);
            s_raw  = [0; cumsum(ds_seg)];

            % ── Вычисление кривизны из XY (Menger curvature) ──────
            % κ = 2 * |cross(v1, v2)| / (|v1| * |v2| * |v1+v2|)
            % Используем формулу через вторую производную:
            % κ = (x'y'' - y'x'') / (x'^2 + y'^2)^(3/2)
            n_pts = length(x_raw);
            kap_raw = zeros(n_pts, 1);

            for k = 2:n_pts-1
                % Центральные разности
                dx1 = x_raw(k) - x_raw(k-1);
                dy1 = y_raw(k) - y_raw(k-1);
                dx2 = x_raw(k+1) - x_raw(k);
                dy2 = y_raw(k+1) - y_raw(k);

                % Первая производная (центральная)
                xp  = (x_raw(k+1) - x_raw(k-1)) / 2;
                yp  = (y_raw(k+1) - y_raw(k-1)) / 2;

                % Вторая производная
                xpp = dx2 - dx1;
                ypp = dy2 - dy1;

                denom = (xp^2 + yp^2)^1.5;
                if denom > 1e-10
                    kap_raw(k) = (xp * ypp - yp * xpp) / denom;
                end
            end
            % Граничные точки
            kap_raw(1)   = kap_raw(2);
            kap_raw(end) = kap_raw(end-1);

            % ── Высотный профиль (нет в CSV — синтетический) ──────
            % Реалистичный профиль для Moscow Raceway (~5.7 м перепад)
            elev_raw = 4.4 + 5.7 * sin(pi * s_raw / s_raw(end)).^2;

            track_loaded = true;
            fprintf('  Loaded from CSV: %s (%d points)\n', csv_file, n_pts);
        end
    catch e
        fprintf('  CSV load failed (%s), using analytical model.\n', e.message);
    end
end

%% ================================================================
%%  АНАЛИТИЧЕСКАЯ МОДЕЛЬ ТРАССЫ (если CSV недоступен)
%% ================================================================
if ~track_loaded
    fprintf('  Building analytical track model...\n');

    % Описание трассы Московский Автодром (4070 м, 13 поворотов)
    % [s_нач, s_кон, кривизна(1/м), Δвысота(м)]
    segments = [
    %  start   end    kappa   dz
       0,      200,   0.000,  0.0;   % Стартовая прямая
       200,    260,  -0.040,  0.5;   % Т1 правый (шпилька)
       260,    320,  -0.035,  0.3;   % Т1 выход
       320,    420,   0.000,  0.8;   % Прямая к Т2
       420,    470,   0.025,  0.2;   % Т2 левый
       470,    520,   0.020,  0.1;   % Т2 выход
       520,    650,   0.000,  1.5;   % Прямая к Т3
       650,    700,  -0.030,  0.5;   % Т3 правый
       700,    760,  -0.025,  0.3;   % Т3 продолжение
       760,    850,   0.000,  0.8;   % Прямая
       850,    910,   0.040,  0.2;   % Т4 левый (быстрый)
       910,    960,   0.035,  0.1;   % Т4 выход
       960,   1050,   0.000,  0.5;   % Прямая
      1050,   1120,  -0.045,  0.4;   % Т5 правый (шпилька)
      1120,   1190,  -0.040,  0.2;   % Т5 выход
      1190,   1280,   0.000,  0.3;   % Прямая
      1280,   1340,   0.035,  0.1;   % Т6 левый
      1340,   1400,   0.030,  0.1;   % Т6 выход
      1400,   1520,   0.000,  0.8;   % Прямая к Т7
      1520,   1600,  -0.050,  0.5;   % Т7 правый (медленный)
      1600,   1680,  -0.045,  0.3;   % Т7 выход
      1680,   1780,   0.000,  0.5;   % Прямая
      1780,   1860,   0.060,  0.2;   % Т8 левый (быстрый)
      1860,   1940,   0.055,  0.1;   % Т8 продолжение
      1940,   2050,   0.000,  0.3;   % Прямая
      2050,   2130,  -0.040,  0.4;   % Т9 правый
      2130,   2210,  -0.035,  0.3;   % Т9 выход
      2210,   2320,   0.000,  0.5;   % Прямая
      2320,   2400,   0.045,  0.2;   % Т10 левый
      2400,   2480,   0.040,  0.1;   % Т10 выход
      2480,   2600,   0.000,  0.8;   % Прямая к Т11
      2600,   2680,  -0.055,  0.5;   % Т11 правый (шпилька)
      2680,   2760,  -0.050,  0.3;   % Т11 выход
      2760,   2870,   0.000,  0.4;   % Прямая
      2870,   2950,   0.030,  0.2;   % Т12 левый
      2950,   3030,   0.025,  0.1;   % Т12 выход
      3030,   3150,   0.000,  0.5;   % Прямая
      3150,   3230,  -0.035,  0.3;   % Т13 правый
      3230,   3310,  -0.030,  0.2;   % Т13 выход
      3310,   4070,   0.000,  0.5;   % Финишная прямая (750 м)
    ];

    ds_step = 5.0;
    s_raw   = (0 : ds_step : 4070)';
    n_pts   = length(s_raw);

    kap_raw  = zeros(n_pts, 1);
    elev_raw = zeros(n_pts, 1);
    w_raw    = ones(n_pts, 1) * 12.0;

    elev_current = 0;
    for k = 1:size(segments, 1)
        s0 = segments(k, 1);
        s1 = segments(k, 2);
        kap = segments(k, 3);
        dz  = segments(k, 4);

        idx = (s_raw >= s0) & (s_raw < s1);
        kap_raw(idx) = kap;

        n_seg = sum(idx);
        if n_seg > 0
            dz_per_pt = dz / n_seg;
            pts = find(idx);
            for j = 1:n_seg
                elev_raw(pts(j)) = elev_current + j * dz_per_pt;
            end
            elev_current = elev_raw(pts(end));
        end
    end

    fprintf('  Analytical model: %d points, ds=%.0f m\n', n_pts, ds_step);
end

%% ================================================================
%%  СГЛАЖИВАНИЕ КРИВИЗНЫ (клотоидные переходные кривые)
%% ================================================================
win = 7;
kap_smooth = smooth_vec(kap_raw, win);

%% ================================================================
%%  ОГРАНИЧЕНИЕ КРИВИЗНЫ (физически реалистичные значения)
%%  Минимальный радиус Moscow Raceway ~ 20 м → κ_max = 0.05
%%  Прямые: |κ| < 0.002
%% ================================================================
kap_smooth = max(-0.12, min(0.12, kap_smooth));

%% ================================================================
%%  УКЛОН: dz/ds
%% ================================================================
n_pts = length(s_raw);
grade = zeros(n_pts, 1);
for k = 2:n_pts
    ds_k = s_raw(k) - s_raw(k-1);
    if ds_k > 0
        grade(k) = (elev_raw(k) - elev_raw(k-1)) / ds_k;
    end
end
grade = smooth_vec(grade, win);
grade = max(-0.05, min(0.05, grade));  % ограничение ±5%

%% ================================================================
%%  ШИРИНА ТРАССЫ И СЕКТОРЫ
%% ================================================================
if track_loaded
    width = smooth_vec(w_raw, 3);
    width = max(8, min(15, width));
else
    width = ones(n_pts, 1) * 12.0;
end

sector = ones(n_pts, 1);
sector(s_raw > s_raw(end) * 0.35) = 2;
sector(s_raw > s_raw(end) * 0.70) = 3;

%% ================================================================
%%  УПАКОВКА РЕЗУЛЬТАТА
%% ================================================================
track.s         = s_raw;
track.curvature = kap_smooth;
track.elevation = elev_raw;
track.grade     = grade;
track.width     = width;
track.sector    = sector;
track.length    = s_raw(end);
track.n_corners = 13;
track.name      = P.track.name;
track.ds        = mean(diff(s_raw));

% Статистика
n_left  = sum(kap_smooth > 0.005);
n_right = sum(kap_smooth < -0.005);
fprintf('  Track: %.0f m  |  Left turns: %.0f pts  |  Right turns: %.0f pts\n', ...
    track.length, n_left, n_right);
fprintf('  Elevation: min=%.1f m  max=%.1f m  range=%.1f m\n', ...
    min(elev_raw), max(elev_raw), max(elev_raw)-min(elev_raw));
fprintf('  Max curvature: %.4f 1/m  (min radius: %.0f m)\n', ...
    max(abs(kap_smooth)), 1/max(abs(kap_smooth)+1e-9));
fprintf('  [OK] Track built: %d points\n\n', n_pts);

end


%% ================================================================
%%  ВСПОМОГАТЕЛЬНЫЕ ФУНКЦИИ
%% ================================================================

function y_smooth = smooth_vec(y, win)
% Простое скользящее среднее (заменяет Matlab smooth() для Octave)
n = length(y);
y_smooth = y;
half = floor(win/2);
for k = 1:n
    i1 = max(1, k-half);
    i2 = min(n, k+half);
    y_smooth(k) = mean(y(i1:i2));
end
end
