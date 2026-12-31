function v = dfdet_cache(op,name,key,val)
%DFDET_CACHE  The caches of the general engine: prepared designs, outer paths, refined lines.
%   v = DFDET_CACHE('get',name,key) is the value stored under key in the cache name ([] if none);
%   DFDET_CACHE('put',name,key,val) stores it (each cache keeps at most 64 entries, the nodes of the U-shapes 8, the oldest dropped beyond;
%   the laws of the formula along parabolas, 'parlaw' (DFDET_PAR), and of a normal component on the shift of the argument,
%   'parslaw', 8 each, the last used kept: a 'get' moves its key to the end);
%   n = DFDET_CACHE('count',name) is the number of entries of the cache name;
%   DFDET_CACHE('clear') drops every entry (the values do not change; the next call builds them again), and with the
%   folder of the MEX file ahead on the path empties the caches of the C engine as well (LTRATIO_MEX('clear')).
persistent C O LK LV
if isempty(C), C = struct(); O = struct(); LK = {{},{}}; LV = {{},{}}; end
v = [];
if nargin > 1 && (strcmp(name,'parlaw') || strcmp(name,'parslaw'))
    % (the two lists of laws: eight keys and values each, the last used last)
    i = 1 + strcmp(name,'parslaw'); j = 0;
    if nargin > 2, j = find(strcmp(LK{i},key),1); if isempty(j), j = 0; end, end
    switch op
        case 'get'
            if j > 0
                v = LV{i}{j};
                if j < numel(LK{i}), LK{i} = LK{i}([1:j-1 j+1:end j]); LV{i} = LV{i}([1:j-1 j+1:end j]); end
            end
        case 'put'
            if j == 0, j = numel(LK{i}) + 1; LK{i}{j} = key; end
            LV{i}{j} = val; v = val;
            if j > 8, LK{i}(1) = []; LV{i}(1) = []; end
        case 'count', v = numel(LK{i});
    end
    return
end
switch op
    case 'get'
        if isfield(C,name) && isKey(C.(name),key)
            v = C.(name)(key);
        end
    case 'put'
        if ~isfield(C,name), C.(name) = containers.Map('KeyType','char','ValueType','any'); O.(name) = {}; end
        m = C.(name);
        if ~isKey(m,key), O.(name){end+1} = key; end
        m(key) = val; %#ok<NASGU>
        cap = 64; if strcmp(name,'ushape'), cap = 8; end
        while numel(O.(name)) > cap
            remove(C.(name),O.(name){1}); O.(name)(1) = [];
        end
        v = val;
    case 'count'
        v = 0; if isfield(C,name), v = C.(name).Count; end
    case 'clear'
        C = struct(); O = struct(); LK = {{},{}}; LV = {{},{}};
        % (with the folder of the MEX file ahead on the path, the caches of the C engine too: its laws of the formula
        % along parabolas, to which DFDET_PAR then hands its calls)
        if ltratio_croute('on'), ltratio_mex('clear'); end
end
end
