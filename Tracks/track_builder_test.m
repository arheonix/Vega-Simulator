function track = track_builder(P)
% =========================================================================
%  TRACK_BUILDER  –  Moscow Raceway GP10  (улучшенная версия)
%
%  Методика построения:
%   1. Загрузка координат (lon, lat, alt) внутренней и внешней границ трассы
%      из файла Excel "Moscow Raceway GP10.xlsx" (322 строки данных, 14 столбцов)
%   2. Преобразование геодезических координат (WGS-84) в декартовы ENU-метры
%   3. Удаление дублирующихся контрольных точек (расстояние < 0.01 м)
%   4. Кубические сплайны (not-a-knot, csapi) по внутренней и внешней границам
%   5. Равномерная дискретизация сплайнов по дуговой длине (шаг ds)
%   6. Центральная линия = среднее между двумя границами
%   7. Кривизна – через аналитические производные сплайна (точнее конечных разностей)
%   8. Атрибуты (поребрики, зелёные зоны) – линейная интерполяция (нет выбросов)
%   9. Препятствия – ближайший сосед из таблицы
%
%  Входные аргументы:
%   P  – структура параметров (из input_params()), необязательна
%        P.track.file  – путь к Excel-файлу (по умолчанию: рядом с m-файлом)
%        P.track.ds    – шаг дискретизации, м (по умолчанию: 1.0)
%        P.track.name  – название трассы
%
%  Поля выходной структуры track:
%   .name             – название трассы
%   .length           – длина центральной линии, м
%   .n_corners        – число поворотов (авто-детектирование)
%   .ds               – фактический шаг дискретизации, м
%   .s                – вектор дистанции вдоль центральной линии [N×1], м
%   .curvature        – кривизна центральной линии [N×1], 1/м
%                       (знак: + = левый поворот, − = правый поворот)
%   .elevation        – высота центральной линии н.у.м. [N×1], м
%   .grade            – продольный уклон dz/ds [N×1], б/р
%   .width            – ширина асфальтового полотна [N×1], м
%   .sector           – номер сектора трассы [N×1] (1–3)
%   .XYZ_inner        – точки внутренней границы [N×3], м (ENU)
%   .XYZ_outer        – точки внешней границы [N×3], м (ENU)
%   .XYZ_center       – точки центральной линии [N×3], м (ENU)
%   .curb_in          – ширина внутреннего поребрика [N×1], м
%   .curb_out         – ширина внешнего поребрика [N×1], м
%   .green_in         – ширина внутренней зелёной зоны [N×1], м
%   .green_out        – ширина внешней зелёной зоны [N×1], м
%   .has_obstacle_in  – флаг препятствия со стороны внутренней границы [N×1]
%   .has_obstacle_out – флаг препятствия со стороны внешней границы [N×1]
%   .ref_lat / .ref_lon / .ref_alt – опорная точка ENU (первая точка внутр. границы)
%
%  Зависимости:
%   MATLAB Curve Fitting Toolbox (csapi, fnval, fnder)
%   -или- Octave splines package (pkg load splines)
%
%  Автор: улучшенная версия на основе оригинального track_builder.m
%  Дата:  2026-06
% =========================================================================

%% ── 0. Параметры по умолчанию ──────────────────────────────────────────
if nargin < 1 || isempty(P)
    P = struct();
end
if ~isfield(P, 'track'), P.track = struct(); end
if ~isfield(P.track, 'file')
    here = fileparts(mfilename('fullpath/Moscow Raceway'));
    P.track.file = fullfile(here, 'Moscow Raceway GP10.xlsx');
end
if ~isfield(P.track, 'ds'),   P.track.ds   = 1.0;  end
if ~isfield(P.track, 'name'), P.track.name = 'Moscow Raceway GP10'; end

ds_target = P.track.ds;

%% ── 1. Загрузка данных из Excel ─────────────────────────────────────────
fprintf('[track_builder] Читаю файл: %s\n', P.track.file);
T = readtable(P.track.file, 'Sheet', 1, 'VariableNamingRule', 'preserve');

% Индексы столбцов (1-based):
%  1  Obstruction inside        → логический флаг препятствия внутри
%  2  Inside green zone, mm     → ширина внутренней зелёной зоны, мм
%  3  Inside curb, mm           → ширина внутреннего поребрика, мм
%  4  Commentary (inside)
%  5  Inside circuit longitude  → долгота внутренней границы
%  6  Inside circuit latitude   → широта внутренней границы
%  7  Inside circuit altitude   → высота внутренней границы, м
%  8  Outside circuit longitude → долгота внешней границы
%  9  Outside circuit latitude  → широта внешней границы
% 10  Outside circuit altitude  → высота внешней границы, м
% 11  Commentary (outside)
% 12  Outside curb, mm          → ширина внешнего поребрика, мм
% 13  Outside green zone, mm    → ширина внешней зелёной зоны, мм
% 14  Obstruction outside       → логический флаг препятствия снаружи

raw = table2array(T);   % все данные как cell → используем отдельно

lon_in_raw  = cell2num_safe(T{:,5});
lat_in_raw  = cell2num_safe(T{:,6});
alt_in_raw  = cell2num_safe(T{:,7});
lon_out_raw = cell2num_safe(T{:,8});
lat_out_raw = cell2num_safe(T{:,9});
alt_out_raw = cell2num_safe(T{:,10});

curb_in_raw  = cell2num_safe(T{:,3});   % мм
curb_out_raw = cell2num_safe(T{:,12});  % мм
grin_raw     = cell2num_safe(T{:,2});   % мм
grout_raw    = cell2num_safe(T{:,13});  % мм

obs_in_raw  = cell2bool_safe(T{:,1});
obs_out_raw = cell2bool_safe(T{:,14});

%% ── 2. Отбор строк с обеими границами ───────────────────────────────────
mask_both = ~isnan(lon_in_raw) & ~isnan(lon_out_raw);
fprintf('[track_builder] Строк с обеими границами: %d\n', sum(mask_both));

lon_in  = lon_in_raw(mask_both);
lat_in  = lat_in_raw(mask_both);
alt_in  = alt_in_raw(mask_both);
lon_out = lon_out_raw(mask_both);
lat_out = lat_out_raw(mask_both);
alt_out = alt_out_raw(mask_both);

curb_in  = fillnan0(curb_in_raw(mask_both))  / 1000;  % мм → м
curb_out = fillnan0(curb_out_raw(mask_both)) / 1000;
grin     = fillnan0(grin_raw(mask_both))     / 1000;
grout    = fillnan0(grout_raw(mask_both))    / 1000;
obs_in   = obs_in_raw(mask_both);
obs_out  = obs_out_raw(mask_both);

%% ── 3. Геодезические → ENU (метры) ─────────────────────────────────────
lat0 = lat_in(1);  lon0 = lon_in(1);  alt0 = alt_in(1);
[X_in_c, Y_in_c, Z_in_c]   = geodetic2enu(lat_in,  lon_in,  alt_in,  lat0, lon0, alt0);
[X_out_c, Y_out_c, Z_out_c] = geodetic2enu(lat_out, lon_out, alt_out, lat0, lon0, alt0);

%% ── 4. Удаление дублирующихся точек ─────────────────────────────────────
tol_dup = 0.01;   % м
[X_in_c, Y_in_c, Z_in_c, attr_in] = dedup(X_in_c, Y_in_c, Z_in_c, tol_dup, ...
    {curb_in, curb_out, grin, grout, double(obs_in), double(obs_out)});
curb_in  = attr_in{1};
curb_out = attr_in{2};
grin     = attr_in{3};
grout    = attr_in{4};
obs_in   = logical(attr_in{5});
obs_out  = logical(attr_in{6});

[X_out_c, Y_out_c, Z_out_c, ~] = dedup(X_out_c, Y_out_c, Z_out_c, tol_dup, {});
fprintf('[track_builder] После дедупликации: inner=%d, outer=%d\n', ...
    numel(X_in_c), numel(X_out_c));

%% ── 5. Кубические сплайны ───────────────────────────────────────────────
ti  = chord_param(X_in_c,  Y_in_c,  Z_in_c);
to  = chord_param(X_out_c, Y_out_c, Z_out_c);

cs_in_x  = csapi(ti, X_in_c);
cs_in_y  = csapi(ti, Y_in_c);
cs_in_z  = csapi(ti, Z_in_c);
cs_out_x = csapi(to, X_out_c);
cs_out_y = csapi(to, Y_out_c);
cs_out_z = csapi(to, Z_out_c);

% Производные сплайнов (для точного расчёта кривизны)
cs_in_dx  = fnder(cs_in_x,  1);
cs_in_dy  = fnder(cs_in_y,  1);
cs_in_d2x = fnder(cs_in_x,  2);
cs_in_d2y = fnder(cs_in_y,  2);

% Линейные интерполяторы для атрибутов (нет выбросов сплайна на ступеньках)
% Используем interp1 при вычислении на равномерной сетке (см. ниже)

%% ── 6. Равномерная дискретизация ────────────────────────────────────────
N_rough = 8000;
t_fine  = linspace(0, 1, N_rough);
Xr = fnval(cs_in_x, t_fine);
Yr = fnval(cs_in_y, t_fine);
Zr = fnval(cs_in_z, t_fine);
s_rough = [0, cumsum(sqrt(diff(Xr).^2 + diff(Yr).^2 + diff(Zr).^2))];
L_inner = s_rough(end);
fprintf('[track_builder] Длина внутренней границы: %.1f м\n', L_inner);

N   = round(L_inner / ds_target) + 1;
s_u = linspace(0, L_inner, N);
t_u = interp1(s_rough, t_fine, s_u, 'pchip');

X_in  = fnval(cs_in_x,  t_u)';
Y_in  = fnval(cs_in_y,  t_u)';
Z_in  = fnval(cs_in_z,  t_u)';
X_out = fnval(cs_out_x, t_u)';
Y_out = fnval(cs_out_y, t_u)';
Z_out = fnval(cs_out_z, t_u)';

%% ── 7. Центральная линия ────────────────────────────────────────────────
X_c = 0.5 * (X_in + X_out);
Y_c = 0.5 * (Y_in + Y_out);
Z_c = 0.5 * (Z_in + Z_out);

ds_vec   = [0; cumsum(sqrt(diff(X_c).^2 + diff(Y_c).^2 + diff(Z_c).^2))];
L_center = ds_vec(end);
fprintf('[track_builder] Длина центральной линии: %.1f м\n', L_center);

%% ── 8. Кривизна (через производные сплайна) ─────────────────────────────
% Вычисляем по внутренней границе (параметризация t_u), затем сглаживаем
dX  = fnval(cs_in_dx,  t_u)';
dY  = fnval(cs_in_dy,  t_u)';
d2X = fnval(cs_in_d2x, t_u)';
d2Y = fnval(cs_in_d2y, t_u)';

kappa_raw = (dX .* d2Y - dY .* d2X) ./ max((dX.^2 + dY.^2).^1.5, 1e-12);
kappa_raw = max(-0.12, min(0.12, kappa_raw));
curvature = smooth_vec(kappa_raw, 15);

%% ── 9. Высота и уклон ───────────────────────────────────────────────────
elevation = Z_c + alt0;   % абсолютная высота н.у.м.
dz_ds     = gradient(Z_c, ds_vec + 1e-9);
grade     = smooth_vec(dz_ds, 11);
grade     = max(-0.08, min(0.08, grade));

%% ── 10. Ширина асфальтового полотна ─────────────────────────────────────
width_raw   = sqrt((X_out-X_in).^2 + (Y_out-Y_in).^2 + (Z_out-Z_in).^2);
width_raw   = max(8, min(25, width_raw));
width       = smooth_vec(width_raw, 11);

%% ── 11. Атрибуты (поребрики, зелёные зоны) – линейная интерп. ──────────
curb_in_s  = max(0, interp1(ti, curb_in,  t_u, 'linear', 'extrap'));
curb_out_s = max(0, interp1(ti, curb_out, t_u, 'linear', 'extrap'));
green_in_s = max(0, interp1(ti, grin,     t_u, 'linear', 'extrap'));
green_out_s= max(0, interp1(ti, grout,    t_u, 'linear', 'extrap'));

% Ограничиваем максимальными значениями из данных
curb_in_s  = min(curb_in_s,  max(curb_in)  + 0.1);
curb_out_s = min(curb_out_s, max(curb_out) + 0.1);
green_in_s = min(green_in_s, max(grin)     + 0.1);
green_out_s= min(green_out_s,max(grout)    + 0.1);

%% ── 12. Препятствия (ближайший сосед) ───────────────────────────────────
idx_b = round(t_u * (numel(obs_in) - 1)) + 1;
idx_b = max(1, min(numel(obs_in), idx_b));
has_obs_in  = obs_in(idx_b);
has_obs_out = obs_out(idx_b);

%% ── 13. Секторы ─────────────────────────────────────────────────────────
sector = ones(N, 1);
sector(ds_vec >= 0.35 * L_center) = 2;
sector(ds_vec >= 0.70 * L_center) = 3;

%% ── 14. Число поворотов ─────────────────────────────────────────────────
n_corners = count_corners(abs(curvature) > 0.02, ds_vec, 10);
fprintf('[track_builder] Поворотов обнаружено: %d\n', n_corners);

%% ── 15. Формирование выходной структуры ─────────────────────────────────
track.name           = P.track.name;
track.length         = L_center;
track.n_corners      = n_corners;
track.ds             = mean(diff(ds_vec));
track.s              = ds_vec;

track.curvature      = curvature(:);
track.elevation      = elevation(:);
track.grade          = grade(:);
track.width          = width(:);
track.sector         = sector;

track.XYZ_inner      = [X_in,  Y_in,  Z_in  + alt0];
track.XYZ_outer      = [X_out, Y_out, Z_out + alt0];
track.XYZ_center     = [X_c,   Y_c,   Z_c   + alt0];

track.curb_in        = curb_in_s(:);
track.curb_out       = curb_out_s(:);
track.green_in       = green_in_s(:);
track.green_out      = green_out_s(:);
track.has_obstacle_in  = has_obs_in(:);
track.has_obstacle_out = has_obs_out(:);

track.ref_lat = lat0;
track.ref_lon = lon0;
track.ref_alt = alt0;

fprintf('[track_builder] Готово. Длина: %.1f м, поворотов: %d, точек: %d\n', ...
    L_center, n_corners, N);

end   % ── конец основной функции ──────────────────────────────────────────


% =========================================================================
%  ВСПОМОГАТЕЛЬНЫЕ ФУНКЦИИ
% =========================================================================

function [xE, yN, zU] = geodetic2enu(lat, lon, alt, lat0, lon0, alt0)
% Преобразование WGS-84 (градусы, м) → локальная ENU (м).
% Плоское приближение: точность ±0.01 % в радиусе 10 км.
    a  = 6378137.0;
    f  = 1/298.257223563;
    e2 = 2*f - f^2;
    lat_r  = deg2rad(lat(:));
    lat0_r = deg2rad(lat0);
    lon_r  = deg2rad(lon(:));
    lon0_r = deg2rad(lon0);
    N_phi  = a / sqrt(1 - e2 * sin(lat0_r)^2);
    Rm     = a * (1 - e2) / (1 - e2 * sin(lat0_r)^2)^1.5;
    xE = (lon_r - lon0_r) * N_phi * cos(lat0_r);
    yN = (lat_r - lat0_r) * Rm;
    zU = alt(:) - alt0;
end


function t = chord_param(X, Y, Z)
% Хордовая параметризация: t ∈ [0,1].
% Дубликаты устраняются добавлением eps.
    d = [0; cumsum(sqrt(diff(X(:)).^2 + diff(Y(:)).^2 + diff(Z(:)).^2))];
    for i = 2:numel(d)
        if d(i) <= d(i-1), d(i) = d(i-1) + 1e-6; end
    end
    t = d / d(end);
end


function [Xo, Yo, Zo, attrs_out] = dedup(X, Y, Z, tol, attrs)
% Удаляет точки, расстояние до предыдущей которых < tol.
    X = X(:); Y = Y(:); Z = Z(:);
    keep = true(numel(X), 1);
    last = 1;
    for i = 2:numel(X)
        d = sqrt((X(i)-X(last))^2 + (Y(i)-Y(last))^2);
        if d < tol
            keep(i) = false;
        else
            last = i;
        end
    end
    Xo = X(keep); Yo = Y(keep); Zo = Z(keep);
    attrs_out = cell(size(attrs));
    for k = 1:numel(attrs)
        a = attrs{k}(:);
        attrs_out{k} = a(keep);
    end
end


function y_s = smooth_vec(y, win)
% Скользящее среднее (совместимо с Octave, не требует Toolbox).
    y = y(:); n = numel(y); half = floor(win/2); y_s = y;
    for i = 1:n
        i1 = max(1, i-half); i2 = min(n, i+half);
        y_s(i) = mean(y(i1:i2));
    end
end


function nc = count_corners(in_corner, s, min_len)
% Подсчёт числа поворотов как связных участков длиннее min_len метров.
    in_corner = in_corner(:); s = s(:);
    nc = 0; i = 1; n = numel(in_corner);
    while i <= n
        if in_corner(i)
            j = i;
            while j <= n && in_corner(j), j = j+1; end
            if s(min(j-1,n)) - s(i) >= min_len, nc = nc+1; end
            i = j;
        else
            i = i+1;
        end
    end
end


function v = fillnan0(v)
% Заменяет NaN нулями.
    v(isnan(v)) = 0;
end


function v = cell2num_safe(c)
% Безопасное преобразование столбца таблицы в double (NaN для нечисловых).
    if isnumeric(c)
        v = double(c);
    elseif iscell(c)
        v = nan(numel(c), 1);
        for i = 1:numel(c)
            x = c{i};
            if isnumeric(x) && ~isempty(x)
                v(i) = double(x);
            elseif ischar(x) || isstring(x)
                n = str2double(x);
                if ~isnan(n), v(i) = n; end
            end
        end
    else
        v = nan(height(c), 1);
    end
end


function v = cell2bool_safe(c)
% Безопасное преобразование столбца в logical.
    if islogical(c)
        v = c;
    elseif isnumeric(c)
        v = logical(c);
    elseif iscell(c)
        v = false(numel(c), 1);
        for i = 1:numel(c)
            x = c{i};
            if islogical(x) && ~isempty(x)
                v(i) = x;
            elseif isnumeric(x) && ~isempty(x)
                v(i) = logical(x);
            elseif ischar(x) || isstring(x)
                v(i) = strcmpi(x, 'true') || strcmp(x, '1');
            end
        end
    else
        v = false(numel(c), 1);
    end
end
