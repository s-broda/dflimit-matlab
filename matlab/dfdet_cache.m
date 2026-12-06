function v = dfdet_cache(op,name,key,val)
%DFDET_CACHE  The caches of the general engine: prepared designs, outer paths, refined lines.
%   v = DFDET_CACHE('get',name,key) is the value stored under key in the cache name ([] if none);
%   DFDET_CACHE('put',name,key,val) stores it (each cache keeps at most 64 entries, the nodes of the U-shapes 8, the oldest dropped beyond;
%   the laws of the formula along parabolas, 'parlaw' (DFDET_PAR), and of a normal component on the shift of the argument,
%   'parslaw', 8 each, the last used kept: a 'get' moves its key to the end);
%   n = DFDET_CACHE('count',name) is the number of entries of the cache name;
%   DFDET_CACHE('clear') drops every entry (the values do not change; the next call builds them again), and with the
%   folder of the MEX file ahead on the path empties the caches of the C engine as well (LTRATIO_MEX('clear')).
persistent C O
if isempty(C), C = struct(); O = struct(); end
v = [];
switch op
    case 'get'
        if isfield(C,name) && isKey(C.(name),key)
            v = C.(name)(key);
            if strcmp(name,'parlaw') || strcmp(name,'parslaw'), O.(name)(strcmp(O.(name),key)) = []; O.(name){end+1} = key; end
        end
    case 'put'
        if ~isfield(C,name), C.(name) = containers.Map('KeyType','char','ValueType','any'); O.(name) = {}; end
        m = C.(name);
        if ~isKey(m,key), O.(name){end+1} = key; end
        m(key) = val; %#ok<NASGU>
        cap = 64; if strcmp(name,'ushape') || strcmp(name,'parlaw') || strcmp(name,'parslaw'), cap = 8; end
        while numel(O.(name)) > cap
            remove(C.(name),O.(name){1}); O.(name)(1) = [];
        end
        v = val;
    case 'count'
        v = 0; if isfield(C,name), v = C.(name).Count; end
    case 'clear'
        C = struct(); O = struct();
        % (with the folder of the MEX file ahead on the path, the caches of the C engine too: its laws of the formula
        % along parabolas, to which DFDET_PAR then hands its calls)
        if ltratio_croute('on'), ltratio_mex('clear'); end
end
end
