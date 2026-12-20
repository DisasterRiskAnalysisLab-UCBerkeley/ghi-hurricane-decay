function f = ghidecay_f(R, C, model, radius)
%GHIDECAY_F  GHI reduction factor f(R,C) during hurricanes.
%   f = GHIDECAY_F(R, C) evaluates the f4 model with R = d/ROCI (recommended).
%   f = GHIDECAY_F(R, C, MODEL, RADIUS) selects MODEL in {'f1','f2','f3','f4'}
%   and RADIUS in {'ROCI','RMW','R0','R34'}.
%
%   f = (a1 + a2*C) .* log((R + b1 + b2*C) ./ (c1 + c2*C))  if R + b < c, else 0
%   GHI during the hurricane = GHI_normal .* exp(f).
%   C: 0 = tropical storm, 1-5 = Saffir-Simpson. C < 0 returns f = 0.
%
%   Parameters are read from ../src/ghidecay/data/parameters.csv (the same file
%   used by the Python package). Requires MATLAB R2019b or later.
%
%   Ceferino, Lin & Xi (2022), Stoch Environ Res Risk Assess 36:2681-2693.

if nargin < 3, model = 'f4'; end
if nargin < 4, radius = 'ROCI'; end

here = fileparts(mfilename('fullpath'));
T = readtable(fullfile(here, '..', 'src', 'ghidecay', 'data', 'parameters.csv'), ...
              'TextType', 'string');
row = T(T.model == string(lower(model)) & T.radius == string(upper(radius)), :);
if height(row) ~= 1
    error('ghidecay_f:badArgs', 'Unknown model/radius: %s / %s', model, radius);
end

[R, C] = deal(R + 0*C, C + 0*R);   % implicit expansion
slope = row.a1 + row.a2 .* C;
shifted = R + row.b1 + row.b2 .* C;
scale = row.c1 + row.c2 .* C;

f = zeros(size(R));
ok = (shifted < scale) & (shifted > 0) & (C >= 0);
f(ok) = slope(ok) .* log(shifted(ok) ./ scale(ok));
end
