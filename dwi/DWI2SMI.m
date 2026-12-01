function [kernel, RotInvs, plm, pred, Kell] = DWI2SMI(pathFiles, nb_comp, num_threads, varargin)
    % DWI2SMI now always loads data from data.nii (can be dwi or rotinvs).
    % Use options.use_rotinvs = true if data.nii contains rotinvs.
    % Usage:
    %   kernel = DWI2SMI(path, nb_comp, num_threads)
    %
    % RotInvs will contain fields S2, S4, S6 if available (or empty if not).

    RotInvs = []; % default return
    plm = []; % default return
    Kell = []; % default return

    if nargin < 2
        error('Number of compartments (nb_comp) must be provided.');
    end

    if nargin < 3 || isempty(num_threads)
        num_threads = 1; % Default to 1 thread if not provided
    end

    % Parse optional input for use_rotinvs flag and Nlevels
    p = inputParser;
    addParameter(p, 'Nlevels', 1);
    addParameter(p, 'flag_fit_fODF', false); % Added by EJ 2026-11-20
    parse(p, varargin{:});
    Nlevels = p.Results.Nlevels;

    if nb_comp == 2
        compartments = {'IAS', 'EAS'};
    elseif nb_comp == 3
        compartments = {'IAS', 'EAS', 'FW'};
    else
        error('nb_comp must be 2 or 3.');
    end

    fprintf('Using compartments: %s\n', strjoin(compartments, ', '));
    fprintf('Processing data in path: %s\n', pathFiles);

    % Load data and options (always from data.nii)
    [data, options] = loadDataAndOptions(pathFiles, compartments, num_threads, Nlevels);

    if p.Results.flag_fit_fODF
        options.flag_fit_fODF = 1;
        options.flag_rectify_fODF = 1;
    else
        options.flag_fit_fODF = 0;
        options.flag_rectify_fODF = 0;
    end
    
    disp(options);
    

    try
        tic
        [out] = SMI.fit(data, options);
        t = toc;
        fprintf('Time SM fit %f s\n', t)

        fprintf('SMI.fit output fields: %s\n', strjoin(fieldnames(out), ', '));

        if isfield(out, 'kernel') % Added by EJ 2026-11-20
            kernel = out.kernel;
        else
            kernel = [];
            warning('SMI.fit did not return ''kernel'' in output.');
        end

        if isfield(out, 'plm_rect')
            plm = out.plm_rect;
            fprintf('plm_rect shape: %s\n', mat2str(size(plm)));
        else
            plm = [];
            warning('SMI.fit did not return ''plm_rect'' in output.');
        end

        if isfield(out, 'pred')
            pred = out.pred;
            fprintf('pred shape: %s\n', mat2str(size(pred)));
        else
            pred = [];
            warning('SMI.fit did not return ''pred'' in output.');
        end

        % Rotational invariants
        if isfield(out, 'Sl')
            try
                Sl = out.Sl;
                % safe indexing in case dimensions differ
                if ndims(Sl) >= 5
                    dims = size(Sl);
                    nOrders = dims(4);
                    RotInvs.S0 = squeeze(Sl(:,:,:,1,:)); % S0 always present
                    % indices: 2 -> S2, 3 -> S4, 4 -> S6 (may be absent depending on lmax)
                    if nOrders >= 2
                        RotInvs.S2 = squeeze(Sl(:,:,:,2,:));
                    else
                        RotInvs.S2 = [];
                    end
                    if nOrders >= 3
                        RotInvs.S4 = squeeze(Sl(:,:,:,3,:));
                    else
                        RotInvs.S4 = [];
                    end
                    if nOrders >= 4
                        RotInvs.S6 = squeeze(Sl(:,:,:,4,:));
                    else
                        RotInvs.S6 = [];
                    end
                else
                    RotInvs = [];
                    warning('out.Sl does not have expected dimensions to extract S2/S4/S6.');
                end
            catch ME2
                RotInvs = [];
                warning('Failed to extract RotInvs from out.Sl: %s', ME2.message);
            end
        else
            RotInvs = [];
            fprintf('No Sl found in SMI.fit output.\n');
        end

        fprintf('Data processed successfully.\n');
    catch ME
        fprintf('Error during fitting: %s\n', ME.message);
        kernel = [];
        RotInvs = [];
        rethrow(ME);
    end
end

function [data, options] = loadDataAndOptions(pathFiles, compartments, num_threads, Nlevels)
    % Always loads data from data.nii (can be dwi or rotinvs)
    fprintf('Loading data and options from path: %s\n', pathFiles);

    nii = load_untouch_nii(fullfile(pathFiles, 'data.nii'));
    data = abs(double(nii.img));

    bval = load(fullfile(pathFiles, 'data.bval'));
    teFile = fullfile(pathFiles, 'data.TE');
    if exist(teFile, 'file')
        TE = load(teFile);
        fprintf('TE loaded from file and will be used.\n');
    else
        TE = [];
        fprintf('TE file not found. TE will not be used.\n');
    end
    beta = load(fullfile(pathFiles, 'data.beta'));
    dirs = load(fullfile(pathFiles, 'data.bvec'));
    sigma_nii = load_untouch_nii(fullfile(pathFiles, 'noise.nii'));
    maskFile = fullfile(pathFiles, 'mask.nii');
    if exist(maskFile, 'file')
        mask_nii = load_untouch_nii(maskFile);
        options.mask = logical(mask_nii.img);
        fprintf('Mask loaded from file and will be used.\n');
    else
        fprintf('Mask file not found. options.mask will not be set.\n');
    end
    options.b = bval;
    options.beta = beta;
    options.dirs = dirs;
    options.TE = TE;
    options.sigma = abs(sigma_nii.img);
    options.path_log = pathFiles;
    options.MergeDistance = 0.1;
    options.compartments = compartments;
    % options.D_FW = 3;
    % options.NoiseBias = 'None';
    % options.MLTraining.bounds = [0.05, 1, 1, 0.1, 0, 50, 50, 0.05; 0.95, 3, 3, 1.2, 1, 150, 120, 0.99];
    % options.Lmax = lmax;
    % options.RotInv_Lmax = lmax; % No rotinvs used, so set to lmax
    
   
    options.Nlevels = Nlevels;
    maxNumCompThreads(num_threads);
    fprintf('Number of threads set to: %d\n', num_threads);
    fprintf('Number of levels set to: %d\n', Nlevels);

    % options.use_rotinvs = use_rotinvs;
end
