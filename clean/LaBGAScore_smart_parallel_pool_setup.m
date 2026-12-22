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
% 1. Profile cap: the parallel profile's NumWorkers, the per-user ceiling
%    (24 by LaBGAScore_set_parallel_profile, i.e. 75% of the physical cores).
% 2. Server cap: 75% of the physical cores not in use by anything outside
%    this Matlab session. "In use" is the larger of
%    a. the OTHER parallel pool workers on this machine, from any user or
%       Matlab session, busy or idle (ps: "MATLAB -parallelserver ...
%       distcomp_evaluate_filetask"), and
%    b. the CPU actually busy outside this session, sampled over 1 s from
%       /proc (all users and programs: fMRIPrep, FSL, other Matlab clients),
%       minus this session's own client and workers.
%    (32 physical cores: idle -> 24; another pool of 18 -> 10; fMRIPrep
%    using 12 cores -> 15.)
%
% Always at least 1 worker. An existing pool of exactly the right size is
% reused; otherwise it is deleted and a new one started.
%
% Leaves nWorkers and maxWorkers in the workspace (callers read nWorkers).
%
% Limitations: the CPU sample is a 1-s snapshot, so a job that starts later
% is not seen; and a. and b. are combined by max, not sum, because busy pool
% workers appear in both (an idle pool plus an unrelated busy job is
% under-counted). Linux only for b.: elsewhere, or if /proc cannot be read,
% the cap falls back to a. with a warning.
%
% -------------------------------------------------------------------------
%
% modified by: Lukas Van Oudenhove
%
% date:   April, 2026
%
% -------------------------------------------------------------------------
%
% LaBGAScore_smart_parallel_pool_setup.m         v3.0
%
% last modified: 2026/12/21
%
% -------------------------------------------------------------------------
%
% v3.0 (2026/12/21)
% - No second 75% on the profile: the profile (24) already is 75% of the
%   physical cores, so 0.75 x 24 = 18 used 56% of an idle server. The pool is
%   now min(profile, server cap): 24 when the server is idle.
% - The server cap also counts CPU in use by any process outside this
%   session (sampled from /proc), not only other pool workers, so heavy
%   non-Matlab jobs now reduce the pool too.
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

% 1. Profile cap: the profile itself (see v3.0)
spps_profile_cap = maxWorkers;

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

% b. CPU busy outside this session over 1 s: /proc/stat busy jiffies minus
% those of this client and its children (its pool workers), in CPUs
spps_busy = NaN;
spps_cmd = sprintf(['own="%d $(pgrep -d '' '' -P %d)"; ' ...
    'j () { s=0; for p in $own; do [ -r /proc/$p/stat ] && s=$((s + $(awk ''{printf "%%.0f", $14+$15}'' /proc/$p/stat))); done; echo $s; }; ' ...
    'b () { awk ''/^cpu /{printf "%%.0f", $2+$3+$4+$7+$8+$9}'' /proc/stat; }; ' ...
    'b1=$(b); o1=$(j); sleep 1; b2=$(b); o2=$(j); echo $(( (b2-b1) - (o2-o1) )) $(getconf CLK_TCK)'], ...
    feature('getpid'), feature('getpid'));
if isunix && ~ismac
    [spps_status, spps_out] = system(spps_cmd);
    spps_val = sscanf(spps_out, '%f');
    if spps_status == 0 && numel(spps_val) == 2 && spps_val(2) > 0
        spps_busy = max(0, spps_val(1) / spps_val(2));
    end
end
if isnan(spps_busy)
    warning('LaBGAScore_smart_parallel_pool_setup: CPU load not sampled; counting other pool workers only');
    spps_other = spps_nother;
else
    spps_other = max(spps_nother, round(spps_busy));
end
spps_server_cap = floor(0.75 * max(0, spps_ncores - spps_other));

nWorkers = max(1, min(spps_profile_cap, spps_server_cap));

% Start or resize pool if needed
if isempty(pool) || pool.NumWorkers ~= nWorkers
    if ~isempty(pool)
        delete(pool);
    end
    pool = parpool(pc, nWorkers);
end

fprintf('Using %d workers (profile cap %d; %d physical cores, other sessions: %d pool workers, %.1f CPUs busy -> server cap %d)\n', ...
    nWorkers, spps_profile_cap, spps_ncores, spps_nother, spps_busy, spps_server_cap);

clear spps_*
