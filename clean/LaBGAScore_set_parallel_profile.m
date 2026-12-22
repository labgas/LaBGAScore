function LaBGAScore_set_parallel_profile(nworkers, npreferred)
% LaBGAScore_set_parallel_profile  Set the lab-standard parallel settings for your MATLAB account
%
% *USAGE*
%
%   LaBGAScore_set_parallel_profile            % lab standard: 24 and 12
%   LaBGAScore_set_parallel_profile(24, 12)    % the same, explicitly
%
% Run once per user (and again after a MATLAB upgrade: settings are stored
% per release, in ~/.matlab/<release>/parallel.mlsettings). It changes only
% your own settings:
%
% - NumWorkers of your default local cluster profile = nworkers (default
%   24). This is the most workers one pool can have in one MATLAB session.
%   LaBGAScore_smart_parallel_pool_setup.m uses all of it (24) on an idle
%   server, fewer when other pools or other busy processes occupy cores
%   (v3.0, 2026-12-21; it used 75% of it, 18, before).
% - Pool preference PreferredNumWorkers = npreferred (default 12): the size
%   of a pool MATLAB starts by itself when a parfor runs without one.
%
% Why 24: the LaBGAS server has 32 PHYSICAL cores (2 x AMD EPYC 7282;
% 64 logical via hyperthreading). MATLAB's default NumWorkers is the
% physical count, 32. Never set it from the logical count (64): workers on
% hyperthreads ran a permutation job ~7x slower than predicted (2026-09-25).
% 24 leaves room for other users.
%
% An open pool keeps its size; the new settings apply to the next pool.
%
% Run it in the MATLAB desktop (or matlab -nodisplay -r). Settings changed
% under matlab -batch are not saved, so the function refuses to run there.
%
% -------------------------------------------------------------------------
%
% author: Lukas Van Oudenhove
%
% date:   December, 2026
%
% -------------------------------------------------------------------------
%
% LaBGAScore_set_parallel_profile.m         v1.0
%
% last modified: 2026/12/15
%
% -------------------------------------------------------------------------

if batchStartupOptionUsed
    % Tested 2026-12-15 (R2021a): settings changed under -batch are not saved.
    error(['Settings are not saved under matlab -batch. Run this in the MATLAB ' ...
        'desktop, or with matlab -nodisplay -r "LaBGAScore_set_parallel_profile; exit"']);
end

if nargin < 1 || isempty(nworkers),   nworkers = 24;   end
if nargin < 2 || isempty(npreferred), npreferred = 12; end

ncores = feature('numcores'); % physical cores
if nworkers > ncores
    error('nworkers (%d) exceeds the %d physical cores of this machine.', nworkers, ncores);
end
npreferred = min(npreferred, nworkers);

profname = parallel.defaultClusterProfile;
pc = parcluster(profname);
if ~isa(pc, 'parallel.cluster.Local')
    error(['Your default cluster profile ''%s'' is not a local profile. ' ...
        'Run parallel.defaultClusterProfile(''local'') first, or ask the lab.'], profname);
end

old_nworkers = pc.NumWorkers;
pc.NumWorkers = nworkers;
saveProfile(pc);

s = parallel.Settings;
old_npreferred = s.Pool.PreferredNumWorkers;
s.Pool.PreferredNumWorkers = npreferred;

fprintf('Profile ''%s'': NumWorkers %d -> %d\n', profname, old_nworkers, nworkers);
fprintf('Pool preference PreferredNumWorkers %d -> %d\n', old_npreferred, npreferred);
fprintf('Saved in %s (applies to new pools)\n', fullfile(prefdir, 'parallel.mlsettings'));

if ~isempty(gcp('nocreate'))
    fprintf('A pool is open in this session; it keeps its size until you delete it: delete(gcp(''nocreate''))\n');
end

end
