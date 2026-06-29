function track = track_builder(P)
% =========================================================================
%  TRACK_BUILDER_TEST  –  Moscow Raceway GP10  (геометрия из GPS-границ)
%
%  Тестовая/улучшенная версия построителя трассы. Строит замкнутую модель
%  трассы по двум НЕЗАВИСИМЫМ контурам (внутренний и внешний), заданным
%  координатами GPS в Excel-файле "Moscow Raceway GP10.xlsx".
%
%  ВАЖНО про структуру данных:
%    Внутренний и внешний контуры — это ДВА РАЗНЫХ замкнутых кольца с
%    РАЗНЫМ числом точек (внутр. ≈ 322 точки / 3809 м, внешн. ≈ 221 точка /
%    3899 м). Они НЕ соответствуют друг другу построчно: точка k внутреннего
%    контура НЕ лежит напротив точки k внешнего. Поэтому центральная линия
%    НЕЛЬЗЯ строить как 0.5*(inner(k)+outer(k)) по номеру строки.
%
%
%  Входные аргументы:
%   P  – структура параметров (необязательна)
%        P.track.file  – путь к Excel-файлу (по умолчанию ищется рядом)
%        P.track.ds    – шаг дискретизации, м (по умолчанию 1.0)
%        P.track.name  – название трассы
%        P.track.win   – окно поиска пары, доля круга (по умолчанию 0.08)
%
%  Поля выходной структуры track:
%   .name .length .n_corners .ds .s .curvature .elevation .grade .width .sector
%   .XYZ_inner .XYZ_outer .XYZ_center        – [N×3] м (ENU + alt0 по Z)
%   .curb_in .curb_out .green_in .green_out  – [N×1] м
%   .has_obstacle_in .has_obstacle_out       – [N×1] логические
%   .ref_lat .ref_lon .ref_alt               – опорная точка ENU
%
%  Замечание: гарантируется замкнутость — XYZ_center(end,:) == XYZ_center(1,:),
%  то же для XYZ_inner / XYZ_outer.
%
%  Зависимости: только базовый MATLAB/Octave (interp1 'pchip', readtable).
%
%  Запуск без выходного аргумента (`track_builder_test`) строит контрольный
%  график: внутренняя/внешняя/центральная линии + профиль ширины и кривизны.
% =========================================================================

%% ── 0. Параметры по умолчанию ──────────────────────────────────────────
if nargin < 1 || isempty(P)
    P = struct();
end
if ~isfield(P, 'track'), P.track = struct(); end

% Путь к файлу: берём указанный, иначе ищем рядом с этим m-файлом
here = fileparts(mfilename('fullpath'));            % .../Tracks
def_file = fullfile(here, 'Moscow Raceway', 'Moscow Raceway GP10.xlsx');
if ~exist(def_file, 'file')
    def_file = fullfile(here, 'Moscow Raceway GP10.xlsx');
end
if ~isfield(P.track, 'file') || isempty(P.track.file) || ~exist(P.track.file, 'file')
    P.track.file = def_file;                        % надёжный фолбэк на GPS-файл
end
if ~isfield(P.track, 'ds')   || isempty(P.track.ds),   P.track.ds   = 1.0;  end
if ~isfield(P.track, 'name') || isempty(P.track.name), P.track.name = 'Moscow Raceway GP10'; end
if ~isfield(P.track, 'win')  || isempty(P.track.win),  P.track.win  = 0.08; end

ds_target = P.track.ds;
win       = P.track.win;     % окно поиска пары (доля длины круга)

%% ── 1. Загрузка данных из Excel ─────────────────────────────────────────
fprintf('[track_builder_test] Читаю файл: %s\n', P.track.file);
if ~exist(P.track.file, 'file')
    error('track_builder_test:fileNotFound', ...
        'Не найден файл трассы: %s', P.track.file);
end
T = readtable(P.track.file, 'Sheet', 1, 'VariableNamingRule', 'preserve');

% Столбцы (1-based):
%  1 Obstruction inside | 2 Inside green,mm | 3 Inside curb,mm | 4 Comment
%  5 Inside lon | 6 Inside lat | 7 Inside alt
%  8 Outside lon | 9 Outside lat | 10 Outside alt | 11 Comment
% 12 Outside curb,mm | 13 Outside green,mm | 14 Obstruction outside

lon_in_raw  = cell2num_safe(T{:,5});
lat_in_raw  = cell2num_safe(T{:,6});
alt_in_raw  = cell2num_safe(T{:,7});
lon_out_raw = cell2num_safe(T{:,8});
lat_out_raw = cell2num_safe(T{:,9});
alt_out_raw = cell2num_safe(T{:,10});

% Атрибуты «своего» контура (мм → м)
curb_in_raw  = fillnan0(cell2num_safe(T{:,3}))  / 1000;   % вдоль внутреннего
grin_raw     = fillnan0(cell2num_safe(T{:,2}))  / 1000;
obs_in_raw   = cell2bool_safe(T{:,1});
curb_out_raw = fillnan0(cell2num_safe(T{:,12})) / 1000;   % вдоль внешнего
grout_raw    = fillnan0(cell2num_safe(T{:,13})) / 1000;
obs_out_raw  = cell2bool_safe(T{:,14});

%% ── 2. Два НЕЗАВИСИМЫХ контура (без построчного спаривания!) ────────────
mask_in  = ~isnan(lon_in_raw)  & ~isnan(lat_in_raw);
mask_out = ~isnan(lon_out_raw) & ~isnan(lat_out_raw);
fprintf('[track_builder_test] Точек: внутр.=%d, внешн.=%d\n', ...
    sum(mask_in), sum(mask_out));

lat0 = lat_in_raw(find(mask_in,1));      % общая опорная точка ENU
lon0 = lon_in_raw(find(mask_in,1));
alt0 = alt_in_raw(find(mask_in,1));

[Xi, Yi, Zi] = geodetic2enu(lat_in_raw(mask_in),  lon_in_raw(mask_in),  ...
                            alt_in_raw(mask_in),  lat0, lon0, alt0);
[Xo, Yo, Zo] = geodetic2enu(lat_out_raw(mask_out), lon_out_raw(mask_out), ...
                            alt_out_raw(mask_out), lat0, lon0, alt0);

curb_in_v = curb_in_raw(mask_in);   grin_v  = grin_raw(mask_in);   obs_in_v  = obs_in_raw(mask_in);
curb_out_v= curb_out_raw(mask_out); grout_v = grout_raw(mask_out); obs_out_v = obs_out_raw(mask_out);

%% ── 3. Дедупликация и ЗАМЫКАНИЕ каждого кольца ──────────────────────────
% ВНИМАНИЕ: исходные точки расставлены НЕРАВНОМЕРНО — в поворотах шаг ~6 м,
% а на прямых попадаются «пропуски» до 240 м (внутр.) и 525 м (внешн.).
% Поэтому удаление выбросов «по соседям» здесь делать НЕЛЬЗЯ (оно ломает
% точки рядом с пропусками). Шум убираем ПОСЛЕ равномерной передискретизации.
tol_dup = 0.01;     % м
[Xi, Yi, Zi, ai] = dedup(Xi, Yi, Zi, tol_dup, {curb_in_v,  grin_v,  double(obs_in_v)});
[Xo, Yo, Zo, ao] = dedup(Xo, Yo, Zo, tol_dup, {curb_out_v, grout_v, double(obs_out_v)});

% Замыкаем кольцо: добавляем стартовую точку в конец (issue: «замкнуть
% последние точки со стартом/финишем»). Это и есть стартовая прямая.
[Xi, Yi, Zi, ai] = close_loop(Xi, Yi, Zi, ai);
[Xo, Yo, Zo, ao] = close_loop(Xo, Yo, Zo, ao);

si = arclen(Xi, Yi, Zi);   Li = si(end);   % дуговая длина замкнутого контура
so = arclen(Xo, Yo, Zo);   Lo = so(end);
fprintf('[track_builder_test] Длина контуров (замкн.): внутр.=%.1f м, внешн.=%.1f м\n', Li, Lo);

%% ── 4. Сглаживающий сплайн + равномерная развёртка ──────────────────────
% СГЛАЖИВАЮЩИЙ сплайн csaps (НЕ интерполяция): убирает метровый GPS-шум,
% на прямых даёт прямую, в поворотах — гладкую дугу (как на офиц. схеме MRW).
% Параметр p_geo тем меньше, чем сильнее сглаживание (см. csaps_resample).
p_geo = 2e-5;
N    = max(50, round(Li / ds_target));
s_in = linspace(0, Li, N+1).';   s_in(end) = [];   % N станций, u∈[0,1)
[Xin, Yin, Zin] = csaps_resample(Xi, Yi, Zi, si, s_in, p_geo);

% Внешний контур — плотная развёртка (для поиска пары), ~1 м.
M     = max(50, round(Lo / 1.0));
s_out = linspace(0, Lo, M+1).';  s_out(end) = [];
[Xon, Yon, Zon] = csaps_resample(Xo, Yo, Zo, so, s_out, p_geo);
u_out = s_out / Lo;                                % норм. дуговая длина внешн.

% Атрибуты «к нормали» (поребрики/зелёные зоны) с ПРАВИЛОМ РАЗРЫВА: если между
% двумя соседними исходными точками большое расстояние (прямая), то поребрика
% там НЕТ, даже если в таблице указана ненулевая ширина. Препятствия — флаги.
gap_thr = 28;                                      % м: сегмент длиннее → «прямая»
[cin,  gin,  oin]  = resample_attr_gap(ai, si, s_in,  gap_thr);
[cout, gout, oout] = resample_attr_gap(ao, so, s_out, gap_thr);

%% ── 5. Границы из координат → СРЕДНЯЯ линия по ним ───────────────────────
% Методика: СНАЧАЛА строятся внутренняя и внешняя границы трассы по
% координатам (сглаженный сплайн + спрямление прямых участков), и УЖЕ ПО НИМ
% строится средняя линия (как середина между границами).

% Шаг 1: спариваем границы МОНОТОННЫМ маршем — индекс внешней точки идёт
%        вперёд вместе с внутренней и НЕ перескакивает на геометрически близкий,
%        но «далёкий по кругу» участок (иначе на прямой пара цепляет границу
%        инфилда и линии пересекаются). Станция k внутр. ↔ станция k внешн.
u_in = s_in / Li;
Xom = zeros(N,1);  Yom = Xom;  Zom = Xom;          % спаренная внешняя граница
curb_out_s = Xom;  green_out_s = Xom;  obs_out_s = false(N,1);
du0 = min(abs(u_out - u_in(1)), 1 - abs(u_out - u_in(1)));
c0 = find(du0 <= win);  if isempty(c0), c0 = (1:M).'; end
[~, j0] = min((Xon(c0)-Xin(1)).^2 + (Yon(c0)-Yin(1)).^2);   m_prev = c0(j0);
back = max(2, round(0.01*M));   fwd = max(4, round(0.06*M));
for k = 1:N
    idxs = mod((m_prev - back : m_prev + fwd) - 1, M) + 1;
    [~, j] = min((Xon(idxs)-Xin(k)).^2 + (Yon(idxs)-Yin(k)).^2);
    m = idxs(j);
    Xom(k) = Xon(m);  Yom(k) = Yon(m);  Zom(k) = Zon(m);
    curb_out_s(k) = cout(m);  green_out_s(k) = gout(m);  obs_out_s(k) = oout(m) > 0.5;
    m_prev = m;
end

% Шаг 2: СРЕДНЯЯ линия = середина между внутренней и (спаренной) внешней.
%        Спрямляем её прямые участки → на прямой центр строго прямой.
X_c = 0.5*(Xin + Xom);  Y_c = 0.5*(Yin + Yom);  Z_c = 0.5*(Zin + Zom);
kapc    = curvature_closed(X_c, Y_c, 3, max(3, round(8/ds_target)));
kap_thr = 4e-3;                                    % |κ| < этого → прямая (R > 250 м)
min_len = max(20, round(60/ds_target));            % мин. длина прямой, ~60 м
st_mask = abs(kapc) < kap_thr;
[X_c, Y_c] = straighten_runs(X_c, Y_c, kapc, kap_thr, min_len);

% Шаг 3: ширина = расстояние между границами; на ПРЯМЫХ участках делаем её
%        ПОСТОЯННОЙ (медиана участка) — тогда прямая не «раздувается» к середине
%        и не сужается к концу. В поворотах ширина меняется естественно.
width = hypot(Xom - Xin /2, Yom - Yin/2);
width = min(max(smooth_closed(width, 15), 7), 20);
width = flatten_runs(width, st_mask, min_len);

% Шаг 4: финальные границы = средняя линия ± ширина/2 · нормаль. Параллельные
%        смещения НЕ пересекаются и остаются прямыми на прямых. Внутренняя
%        сторона у простого замкнутого контура одна на весь круг → единый знак.
ip = mod((1:N).', N) + 1;   im = mod((1:N).' - 2, N) + 1;
tx = X_c(ip) - X_c(im);   ty = Y_c(ip) - Y_c(im);   tl = hypot(tx, ty);
nx = -ty ./ tl;   ny = tx ./ tl;
sg = sign(sum(sign((Xin - X_c).*nx + (Yin - Y_c).*ny)));  if sg == 0, sg = 1; end
hw = width / 2;
X_in  = X_c + sg*hw.*nx;   Y_in  = Y_c + sg*hw.*ny;   Z_in  = Zin;     % внутр. кромка
X_out = X_c - sg*hw.*nx;   Y_out = Y_c - sg*hw.*ny;   Z_out = Zom;     % внешн. кромка

% Кривизна по средней линии (циркулярно).
curv_ring = curvature_closed(X_c, Y_c, 5, max(3, round(5/ds_target)));

% --- Замыкаем все линии: последняя точка == стартовая --------------------
X_in  = [X_in;  X_in(1)];   Y_in  = [Y_in;  Y_in(1)];   Z_in  = [Z_in;  Z_in(1)];
X_out = [X_out; X_out(1)];  Y_out = [Y_out; Y_out(1)];  Z_out = [Z_out; Z_out(1)];
X_c   = [X_c;   X_c(1)];    Y_c   = [Y_c;   Y_c(1)];    Z_c   = [Z_c;   Z_c(1)];
width = [width; width(1)];  curv_ring = [curv_ring; curv_ring(1)];
cin   = [cin;   cin(1)];    gin   = [gin;   gin(1)];    oin   = [oin;   oin(1)];
curb_out_s  = [curb_out_s;  curb_out_s(1)];
green_out_s = [green_out_s; green_out_s(1)];
obs_out_s   = [obs_out_s;   obs_out_s(1)];
Np = N + 1;

ds_vec   = arclen(X_c, Y_c, Z_c);
L_center = ds_vec(end);
fprintf('[track_builder_test] Длина центральной линии: %.1f м (замкнута, разрыв %.3f м)\n', ...
    L_center, hypot(X_c(end)-X_c(1), Y_c(end)-Y_c(1)));

%% ── 6. Ширина асфальта ──────────────────────────────────────────────────
width = smooth_vec(width, 9);

%% ── 7. Кривизна центральной линии ───────────────────────────────────────
% Знак: + = левый поворот, − = правый. Финальное сглаживание и ограничение
% физическим пределом ±0.08 1/м (мин. радиус ≈12.5 м).
curvature = max(-0.08, min(0.08, smooth_vec(curv_ring, 11)));

%% ── 8. Высота и уклон ───────────────────────────────────────────────────
elevation = Z_c + alt0;
grade     = gradient(Z_c, ds_vec);
grade     = smooth_vec(grade, 11);
grade     = max(-0.08, min(0.08, grade));

%% ── 9. Атрибуты ─────────────────────────────────────────────────────────
curb_in_s   = max(0, smooth_vec(cin, 5));
green_in_s  = max(0, smooth_vec(gin, 5));
curb_out_sm = max(0, smooth_vec(curb_out_s, 5));
green_out_sm= max(0, smooth_vec(green_out_s, 5));
has_obs_in  = oin       > 0.5;
has_obs_out = obs_out_s;            % уже логический

%% ── 10. Секторы ─────────────────────────────────────────────────────────
sector = ones(Np, 1);
sector(ds_vec >= 0.35 * L_center) = 2;
sector(ds_vec >= 0.70 * L_center) = 3;

%% ── 11. Число поворотов ─────────────────────────────────────────────────
n_corners = count_corners(abs(curvature) > 0.02, ds_vec, 10);
fprintf('[track_builder_test] Поворотов обнаружено: %d\n', n_corners);

%% ── 12. Выходная структура ──────────────────────────────────────────────
track.name        = P.track.name;
track.length      = L_center;
track.n_corners   = n_corners;
track.ds          = mean(diff(ds_vec));
track.s           = ds_vec;

track.curvature   = curvature(:);
track.elevation   = elevation(:);
track.grade       = grade(:);
track.width       = width(:);
track.sector      = sector;

track.XYZ_inner   = [X_in,  Y_in,  Z_in  + alt0];
track.XYZ_outer   = [X_out, Y_out, Z_out + alt0];
track.XYZ_center  = [X_c,   Y_c,   Z_c   + alt0];

track.curb_in        = curb_in_s(:);
track.curb_out       = curb_out_sm(:);
track.green_in       = green_in_s(:);
track.green_out      = green_out_sm(:);
track.has_obstacle_in  = has_obs_in(:);
track.has_obstacle_out = has_obs_out(:);

track.ref_lat = lat0;  track.ref_lon = lon0;  track.ref_alt = alt0;

fprintf('[track_builder_test] Готово. Длина: %.1f м, ширина(мед.): %.1f м, поворотов: %d, точек: %d\n', ...
    L_center, median(width), n_corners, Np);

%% ── 13. Контрольный график (только при запуске без выходного аргумента) ──
if nargout == 0
    plot_track(track);
    clear track;        % не печатать структуру в командное окно
end

end   % ── конец основной функции ──────────────────────────────────────────


% =========================================================================
%  ВСПОМОГАТЕЛЬНЫЕ ФУНКЦИИ
% =========================================================================

function [xE, yN, zU] = geodetic2enu(lat, lon, alt, lat0, lon0, alt0)
% WGS-84 (градусы, м) → локальная ENU (м). Плоское приближение.
    a  = 6378137.0;  f = 1/298.257223563;  e2 = 2*f - f^2;
    lat_r  = deg2rad(lat(:));   lat0_r = deg2rad(lat0);
    lon_r  = deg2rad(lon(:));   lon0_r = deg2rad(lon0);
    N_phi  = a / sqrt(1 - e2 * sin(lat0_r)^2);
    Rm     = a * (1 - e2) / (1 - e2 * sin(lat0_r)^2)^1.5;
    xE = (lon_r - lon0_r) * N_phi * cos(lat0_r);
    yN = (lat_r - lat0_r) * Rm;
    zU = alt(:) - alt0;
end


function s = arclen(X, Y, Z)
% Накопленная дуговая длина (3D) вдоль набора точек, столбец.
    s = [0; cumsum(sqrt(diff(X(:)).^2 + diff(Y(:)).^2 + diff(Z(:)).^2))];
end


function [Xo, Yo, Zo, attrs_out] = dedup(X, Y, Z, tol, attrs)
% Удаляет точки ближе tol (в плане XY) к предыдущей сохранённой.
    X = X(:); Y = Y(:); Z = Z(:);
    keep = true(numel(X), 1);  last = 1;
    for i = 2:numel(X)
        if hypot(X(i)-X(last), Y(i)-Y(last)) < tol
            keep(i) = false;
        else
            last = i;
        end
    end
    Xo = X(keep); Yo = Y(keep); Zo = Z(keep);
    attrs_out = cell(size(attrs));
    for k = 1:numel(attrs)
        a = attrs{k}(:);  attrs_out{k} = a(keep);
    end
end


function [Xc, Yc, Zc, attrs] = close_loop(X, Y, Z, attrs)
% Замыкает кольцо: если стартовая и конечная точки различаются, добавляет
% копию стартовой точки в конец (формирует стартовую/финишную прямую).
    X = X(:); Y = Y(:); Z = Z(:);
    if hypot(X(end)-X(1), Y(end)-Y(1)) > 1e-6
        Xc = [X; X(1)];  Yc = [Y; Y(1)];  Zc = [Z; Z(1)];
        for k = 1:numel(attrs)
            a = attrs{k}(:);  attrs{k} = [a; a(1)];
        end
    else
        Xc = X;  Yc = Y;  Zc = Z;
    end
end


function [Xq, Yq, Zq] = csaps_resample(X, Y, Z, s, sq, p)
% СГЛАЖИВАЮЩИЙ периодический сплайн + развёртка по дуговой длине.
% Контур (X(1)==X(end)) продлевается на период в обе стороны → нет разрыва на
% стыке старт/финиш. csaps(p): p→1 интерполяция (шумно), p→0 прямая; промежут.
% p фильтрует GPS-шум, сохраняя повороты. Фолбэк (нет Curve Fitting Toolbox):
% pchip + периодическое сглаживание.
    X = X(:); Y = Y(:); Z = Z(:); s = s(:); L = s(end);
    s_ext = [s(1:end-1) - L; s; s(2:end) + L];
    Xe = [X(1:end-1); X; X(2:end)];
    Ye = [Y(1:end-1); Y; Y(2:end)];
    Ze = [Z(1:end-1); Z; Z(2:end)];
    if exist('csaps', 'file') == 2
        Xq = fnval(csaps(s_ext, Xe, p), sq);
        Yq = fnval(csaps(s_ext, Ye, p), sq);
        Zq = fnval(csaps(s_ext, Ze, p), sq);
    else
        Xq = smooth_closed(interp1(s_ext, Xe, sq, 'pchip'), 9);
        Yq = smooth_closed(interp1(s_ext, Ye, sq, 'pchip'), 9);
        Zq = smooth_closed(interp1(s_ext, Ze, sq, 'pchip'), 9);
    end
    Xq = Xq(:); Yq = Yq(:); Zq = Zq(:);
end


function varargout = resample_attr_gap(attrs, s, sq, gap_thr)
% Линейная периодическая интерполяция атрибутов «к нормали» + ПРАВИЛО РАЗРЫВА:
% на сегментах длиннее gap_thr (прямые) значение обнуляется (поребрика нет).
    s = s(:);  n = numel(s);  L = s(end);
    seg_gap = diff(s);                          % длина сегмента i = [s(i),s(i+1)]
    dense   = double(seg_gap < gap_thr);        % 1 — поребрик возможен
    bins = discretize(sq(:), s);                % номер сегмента для каждой станции
    bins(isnan(bins)) = n - 1;
    dmask = dense(bins);
    s_ext = [s(1:end-1) - L; s; s(2:end) + L];
    varargout = cell(1, numel(attrs));
    for k = 1:numel(attrs)
        a = attrs{k}(:);
        av = interp1(s_ext, [a(1:end-1); a; a(2:end)], sq(:), 'linear');
        varargout{k} = av .* dmask;             % обнуляем на «прямых» сегментах
    end
end


function y_s = smooth_vec(y, win)
% Скользящее среднее (без Toolbox).
    y = y(:); n = numel(y); half = floor(win/2); y_s = y;
    for i = 1:n
        i1 = max(1, i-half); i2 = min(n, i+half);
        y_s(i) = mean(y(i1:i2));
    end
end


function y_s = smooth_closed(y, win)
% Периодическое скользящее среднее для замкнутого кольца (без краевых эффектов).
    y = y(:); n = numel(y); half = floor(win/2);
    if n <= 2*half, y_s = y; return; end
    ext = [y(n-half+1:n); y; y(1:half)];
    y_s = y;
    for i = 1:n
        y_s(i) = mean(ext(i:i+2*half));
    end
end


function k = curvature_closed(X, Y, sw, h)
% Кривизна замкнутого кольца (без дубля стартовой точки) через ЦИРКУЛЯРНЫЕ
% центральные разности с ШИРОКИМ шагом h (в индексах ≈ в метрах) по слегка
% сглаженным координатам. Широкий шаблон делит шум 2-й производной на h²,
% сохраняя реальные повороты (которые тянутся на десятки метров).
    X = smooth_closed(X(:), sw);  Y = smooth_closed(Y(:), sw);
    n = numel(X);  h = max(1, min(h, floor((n-1)/2)));
    idx = (1:n).';
    ip = mod(idx - 1 + h, n) + 1;     % i+h (циклически)
    im = mod(idx - 1 - h, n) + 1;     % i-h (циклически)
    dx  = (X(ip) - X(im)) / (2*h);    dy  = (Y(ip) - Y(im)) / (2*h);
    ddx = (X(ip) - 2*X + X(im)) / h^2;
    ddy = (Y(ip) - 2*Y + Y(im)) / h^2;
    k = (dx .* ddy - dy .* ddx) ./ max((dx.^2 + dy.^2).^1.5, 1e-9);
    % Медианный фильтр убирает одиночные «иглы» от GPS-выбросов,
    % не размывая реальные повороты (они тянутся на десятки метров).
    k = medfilt_closed(k, 7);
end


function [X, Y] = straighten_runs(X, Y, kap, kap_thr, min_pts)
% Заменяет ПРЯМЫЕ участки (|кривизна| < kap_thr длиной ≥ min_pts точек) точной
% прямой: точки участка кладутся на хорду между его концами с сохранением
% дуговых пропорций. Концы участка не двигаются → стык с поворотом непрерывен.
% Замкнутость учитывается через циклический сдвиг к «не-прямой» точке.
    X = X(:);  Y = Y(:);
    st = abs(kap(:)) < kap_thr;
    if ~any(~st) || ~any(st), return; end          % весь круг прямой/кривой — пропуск
    sh = find(~st, 1) - 1;                          % сдвиг, чтобы стык не рвал участок
    Xr = circshift(X, -sh);  Yr = circshift(Y, -sh);  str = circshift(st, -sh);
    d = diff([0; str; 0]);  starts = find(d == 1);  ends = find(d == -1) - 1;
    for r = 1:numel(starts)
        a = starts(r);  b = ends(r);
        if b - a + 1 >= min_pts
            seg = a:b;
            sl = [0; cumsum(hypot(diff(Xr(seg)), diff(Yr(seg))))];
            f  = sl / sl(end);                      % доля дуги вдоль участка
            Xr(seg) = Xr(a) + f*(Xr(b) - Xr(a));
            Yr(seg) = Yr(a) + f*(Yr(b) - Yr(a));
        end
    end
    X = circshift(Xr, sh);  Y = circshift(Yr, sh);
end


function w = flatten_runs(w, st, min_pts)
% На связных «прямых» участках (st=true, длиной ≥ min_pts) делает значение
% ПОСТОЯННЫМ (медиана участка) — чтобы ширина не «гуляла» вдоль прямой.
% Замкнутость учитывается циклическим сдвигом к «не-прямой» точке.
    w = w(:);  st = st(:);
    if ~any(~st) || ~any(st), return; end
    sh = find(~st, 1) - 1;
    wr = circshift(w, -sh);  sr = circshift(st, -sh);
    d = diff([0; sr; 0]);  starts = find(d == 1);  ends = find(d == -1) - 1;
    for r = 1:numel(starts)
        a = starts(r);  b = ends(r);
        if b - a + 1 >= min_pts, wr(a:b) = median(wr(a:b)); end
    end
    w = circshift(wr, sh);
end


function y = medfilt_closed(x, win)
% Циркулярный медианный фильтр (без Signal Processing Toolbox).
    x = x(:); n = numel(x); half = floor(win/2);
    if n <= 2*half, y = x; return; end
    ext = [x(n-half+1:n); x; x(1:half)];
    y = x;
    for i = 1:n
        y(i) = median(ext(i:i+2*half));
    end
end


function nc = count_corners(in_corner, s, min_len)
% Число поворотов = связные участки |кривизны| длиннее min_len метров.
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
    v(isnan(v)) = 0;
end


function v = cell2num_safe(c)
% Столбец таблицы → double (NaN для нечисловых/пустых).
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
        v = nan(numel(c), 1);
    end
end


function v = cell2bool_safe(c)
% Столбец таблицы → logical.
    if islogical(c)
        v = c(:);
    elseif isnumeric(c)
        v = logical(c(:));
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


function plot_track(track)
% Контрольная визуализация: план трассы + профили ширины/кривизны.
    Xi = track.XYZ_inner(:,1);  Yi = track.XYZ_inner(:,2);
    Xo = track.XYZ_outer(:,1);  Yo = track.XYZ_outer(:,2);
    Xc = track.XYZ_center(:,1); Yc = track.XYZ_center(:,2);

    figure('Name', 'track_builder_test', 'Color', 'w');
    subplot(1,2,1); hold on; axis equal; grid on;
    plot(Xi, Yi, '-', 'Color', [0.20 0.40 0.85], 'LineWidth', 1.0);
    plot(Xo, Yo, '-', 'Color', [0.85 0.20 0.25], 'LineWidth', 1.0);
    plot(Xc, Yc, '-', 'Color', [0.10 0.60 0.20], 'LineWidth', 1.6);
    plot(Xc(1), Yc(1), 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 8);
    legend({'внутренняя', 'внешняя', 'центральная', 'старт/финиш'}, 'Location', 'best');
    title(sprintf('%s — план (L=%.0f м, %d поворотов)', ...
        track.name, track.length, track.n_corners));
    xlabel('E, м'); ylabel('N, м');

    subplot(2,2,2); plot(track.s, track.width, 'LineWidth', 1.2); grid on;
    title(sprintf('Ширина (мед. %.1f м)', median(track.width)));
    xlabel('s, м'); ylabel('ширина, м'); ylim([0 max(track.width)+2]);

    subplot(2,2,4); plot(track.s, track.curvature, 'LineWidth', 1.2); grid on;
    title('Кривизна центральной линии'); xlabel('s, м'); ylabel('\kappa, 1/м');
end

