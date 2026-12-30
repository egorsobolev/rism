function S = straj_read(fn)
%STRAJ_READ Read a straj binary file in the native byte order.
% S.l contains distances as rows (atom pairs) and columns (frames).
% Pair order is (2,1), (3,1), (3,2), ..., with one-based atom indices.

if nargin < 1
  error('Specify filename');
end

f = fopen(fn, 'rb');
if f < 0
  error('Cannot open file: %s', fn);
end
cleanup = onCleanup(@() fclose(f));

header = fread(f, 3, 'int32');
if numel(header) ~= 3
  error('Incomplete straj header');
end
S.natm = header(1);
S.nfun = header(2);
S.nfrm = header(3);
if S.natm < 1 || S.nfun ~= S.natm * (S.natm - 1) / 2 || S.nfrm < 0
  error('Invalid straj header');
end

stats = fread(f, 4 * S.nfun, 'double');
if numel(stats) ~= 4 * S.nfun
  error('Incomplete straj statistics');
end
stats = reshape(stats, S.nfun, 4);
S.mn = stats(:, 1);
S.mx = stats(:, 2);
S.mean = stats(:, 3);
S.std = stats(:, 4);

values = fread(f, S.nfun * S.nfrm, 'single');
if numel(values) ~= S.nfun * S.nfrm
  error('Incomplete straj frames');
end
S.l = reshape(values, S.nfun, S.nfrm);
end
