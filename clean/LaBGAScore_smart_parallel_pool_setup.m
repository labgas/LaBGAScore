%% LaBGAScore_smart_parallel_pool_setup.m
%
%
% *USAGE*
%
% This script sets up (or resizes) a Matlab parallel pool so that parallel
% jobs share a multi-user server instead of each claiming most of its cores.
%
% The pool size is the smaller of two caps:
%
% 1. Profile cap: 75% of the parallel profile's NumWorkers, at most
%    NumWorkers - 1 (profile 24 -> 18 workers).
% 2. Server cap: 75% of the physical cores not already used by OTHER parallel
%    pool workers on this machine, from any user or Matlab session. Workers
%    are found with ps as "MATLAB -parallelserver ... distcomp_evaluate_filetask"
%    processes; this session's own workers are excluded. (32 physical cores:
%    nothing else running -> 24; another pool of 18 running -> 10.)
%
% Always at least 1 worker. An existing pool of exactly the right size is
% reused; otherwise it is deleted and a new one started.
%
% Leaves nWorkers and maxWorkers in the workspace (callers read nWorkers).
%
% Limitation: the server cap counts pool workers only. Other heavy processes
% (a multithreaded Matlab client, FSL, fMRIPrep) are not counted.
%
% -------------------------------------------------------------------------
%
% modified by: Lukas Van Oudenhove
%
% date:   April, 2026
%
% -------------------------------------------------------------------------
%
% LaBGAScore_smart_parallel_pool_setup.m         v2.0
%
% last modified: 2026/12/15
%
% -------------------------------------------------------------------------
%
% v2.0 (2026/12/15)
% - Profile cap is 75% of the profile NumWorkers. It was 75% of the profile
%   minus this session's own pool, so a second call in one session shrank
%   the pool (18 -> 4) and restarted it.
% - New server cap from the pool workers of other sessions and users.
% - An existing pool of the right size is reused.
%
% Why 75%, and why the profile must reflect PHYSICAL cores (2026-09-25):
% on this machine (AMD EPYC 7282, 2 sockets x 16 = 32 physical, 64 logical
% via SMT2) a profile pushed to 40 from /proc's logical count made a
% permutation job run ~7x slower than predicted: every worker pegged at 99%,
% but 8 of them on hyperthreads and all of them thrashing a 64 MiB
% per-socket L3 with a 175 MB feature matrix. Do not size the profile from
% the logical count. The profile is 24 since 2026-12-15.
%
%
%% SET UP PARALLEL POOL
% -------------------------------------------------------------------------

pc = parcluster;
maxWorkers = pc.NumWorkers;
pool = gcp('nocreate');

% 1. Profile cap
spps_profile_cap = min(floor(0.75 * maxWorkers), maxWorkers - 1);

% 2. Server cap
spps_ncores = feature('numcores'); % physical cores
spps_nother = 0;
[spps_status, spps_ps] = system('ps -ww -eo ppid=,args=');
if spps_status == 0
    spps_lines = strsplit(strtrim(spps_ps), newline);
    spps_isworker = contains(spps_lines, '-parallelserver') & ...
        contains(spps_lines, 'distcomp_evaluate_filetask');
    spps_ppid = str2double(regexp(spps_lines(spps_isworker), '\d+', 'match', 'once'));
    spps_nother = sum(spps_ppid ~= feature('getpid'));
else
    warning('LaBGAScore_smart_parallel_pool_setup: ps failed; other sessions'' workers not counted');
end
spps_server_cap = floor(0.75 * (spps_ncores - spps_nother));

nWorkers = max(1, min(spps_profile_cap, spps_server_cap));

% Start or resize pool if needed
if isempty(pool) || pool.NumWorkers ~= nWorkers
    if ~isempty(pool)
        delete(pool);
    end
    pool = parpool(pc, nWorkers);
end

fprintf('Using %d workers (profile %d -> cap %d; %d physical cores, %d workers of other sessions -> cap %d)\n', ...
    nWorkers, maxWorkers, spps_profile_cap, spps_ncores, spps_nother, spps_server_cap);

clear spps_*
