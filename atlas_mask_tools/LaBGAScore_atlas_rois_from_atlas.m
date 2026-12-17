%% LaBGAScore_atlas_rois_from_atlas.m
%
%
% *USAGE*
%
% This script creates rois by combining regions from one or more atlases,
% and automatically saves the rois as atlas objects and optionallly as .nii files
% in maskdir of secondlevel model
%
% There is an option to save a single file including all flat rois
% (i.e. with one index per newly created roi) as atlas object and/or .nii
% file
%
% Script should be run from the root directory of the superdataset, e.g.
% /data/proj_discoverie
%
%
% *WHO CONSUMES THE OUTPUT*
%
% prep_3a_run_second_level_regression_and_save.m (CANlab_help_examples, LaBGAS
% fork) with doroi_analysis = true. It loads
%
%     <maskdir>/<roi_modelname>_rois_<roi_set_name>.mat
%
% and does NOT create it, so run this script first, with the same
% roi_modelname and roi_set_name as that model's a2_set_default_options.
%
% Note prep_3a loads from the maskdir of the model it is running, whatever
% roi_modelname says - roi_modelname is only a filename prefix. To reuse an roi
% set across models, copy the .mat into the other model's maskdir.
%
%
% *OPTIONS*
%
% * save_original_roi_atlas_obj = true/false      saves original roi atlas objects (i.e. BEFORE merging selected parcels into one roi atlas object, hence one index per parcel)
%                                                  useful/needed if you want to label your voxel-wise analyses with the labels included in your mask
%
%                                                  flat roi atlas objects (i.e. AFTER merging selected parcels into one roi atlas object, hence one index for the entire roi)
%                                                  will always be saved as they are needed to extract roi averages using functionality in prep_3a script
%
% * write_roi2nii = true/false                    writes .nii files for each of the flat roi atlas objects, which can be useful for some purposes
%
% * save_combined_roi_atlas_obj = true/false      saves a single atlas object combining all flat roi atlas objects, useful for doing parcel-wise analyses in all rois
%
% * write_combinedroi2nii = true/false            writes .nii file for the combined flat roi atlas object, which can be useful for some purposes
%
% * roi_modelname                                 prefix added to names of saved roi files written to model-specific maskdir
%
% * roi_set_name                                  descriptive name for the set of rois, included in the saved filenames
%
%
% *DEPENDENCIES*
%
% CANlab's CanlabCore and Neuroimaging_Pattern_Masks Github repos on your Matlab path
% if needed, clone from https://github.com/canlab
%
%
% *NOTES*
%
% This script is checked in as a worked example for one specific study/model
% (roi_modelname 'bit_rew_m1m', reward-region roi labels, etc.) rather than a
% fully generic template - the atlas/label/ROI names in the body below are
% study-specific and need adapting for your own study
%
% A GRANULARITY LEVEL MAY BE LEFT EMPTY. Set labelsN, roi_namesN and
% roi_bilateral_idxN all to {} / [] and that level contributes nothing. All
% three must be emptied together - a guard enforces that, because a stale
% roi_bilateral_idxN left behind makes nr_roisN disagree with the labels
% actually present.
%
% As of v1.6 the per-level 'while roi_counter < nr_roisN' wrapper is gone. It
% was redundant - the inner for loop builds every ROI in a single pass - and
% it caused two failures: an INFINITE LOOP when a level's labels were emptied
% while nr_roisN stayed positive, and a silent no-op for a level holding ONE
% unilateral ROI, where nr_roisN = 1 made the entry condition 1 < 1 false so
% that ROI was never built.
%
% ROIS ARE MADE MUTUALLY EXCLUSIVE (v1.7). Two ways in which they overlapped:
%
%   1. NESTED LABELS. Granularity levels are nested, so a coarse label can
%      contain a finer one used for another roi. In canlab2024,
%      'insula_anterior' (labels_4) contains Ctx_MI (labels_2).
%   2. SHARED BORDER VOXELS. Probabilistic parcels overlap where both exceed
%      the probability threshold, so even rois built from different parcels
%      share voxels.
%
% prep_3a merges the flat rois with 'noreplace', so overlap silently removed
% voxels from the later roi. A nested roi was emptied, which left a gap in the
% labels; apply_parcellation renumbers labels without gaps, so every later roi
% mean ended up under the WRONG NAME and the last columns were NaN.
%
% Each shared voxel now goes to the roi with the highest probability, and the
% script errors if that leaves an roi empty, and warns if it loses more than half
% its voxels. Fix 1 in your label lists: list the finer labels of the coarse
% region, minus the one used elsewhere.
%
% Only the FLAT rois are made exclusive. The per-parcel roi_atlases are not.
%
% -------------------------------------------------------------------------
%
% modified by: Aleksandra Budzinska, Lukas Van Oudenhove
%
% date:   KU Leuven, July, 2022
%
% -------------------------------------------------------------------------
%
% LaBGAScore_atlas_rois_from_atlas.m          v1.7
%
% last modified: 2026/12/17


%% SET OPTIONS, DEFINE DIRS, AND SPECIFY MODEL AND ROI SET NAMES
% -------------------------------------------------------------------------

save_original_roi_atlas_obj = true;
write_roi2nii = true;
save_combined_roi_atlas_obj = true;
write_combinedroi2nii = true;


% STUDY- AND MODEL-SPECIFIC SCRIPTS/VARS

LaBGAScore_prep_s0_define_directories;
a_set_up_paths_always_run_first;

roi_modelname = 'bit_rew_m1m';          % prefix which will be added to names of saved roi files which will be written in model-specific maskdir
roi_set_name = 'reward_regions';        % descriptive name for set of rois which will be included in filename


%% LOAD ATLAS(ES)
%--------------------------------------------------------------------------

atlasname1 = 'canlab2024_fine_2mm';
atlas1 = load_atlas(atlasname1); % CANlab atlas object

%atlasname2 = 'cit168';
%atlas2 = load_atlas(atlasname2);

% ...

% NOTE: you can not only load CANlab atlases using keywords as in this example,
% but any atlas you like by creating a new atlas object from a .nii atlas image, 
% e.g. aicha = atlas('/opt/KUL_apps/spm12/atlas/AICHA.nii');
% see help atlas for adding labels etc


%% SELECT REGIONS TO BE INCLUDED AT THE LOWEST LEVEL OF GRANULARITY
%--------------------------------------------------------------------------

% NOTE: this is level 'labels_4' in canlab2024

granularity1 = 'labels_4';
labels1 = {{'insula_anterior','insula_operculum'},{'VStriatum'},{'CAU'},{'PUT'}}; % cell array of cell arrays grouping labels that should be joined into one ROI
roi_names1 = {'amINS','ventral_striatum','caudate','putamen'};
roi_bilateral_idx1 = [true true true true];

nr_rois1 = ((size(roi_names1,2)*2) - (size(roi_names1,2) - sum(roi_bilateral_idx1)));

if ~isequal(numel(labels1), numel(roi_names1), numel(roi_bilateral_idx1))
    error(['Level 1: labels1 (%d), roi_names1 (%d) and roi_bilateral_idx1 (%d) must have the same ' ...
        'number of entries. Emptying a level means emptying all three; leaving a stale roi_bilateral_idx ' ...
        'behind makes nr_rois1 disagree with the labels actually present.'], ...
        numel(labels1), numel(roi_names1), numel(roi_bilateral_idx1));
end
roi_atlases1_flat = cell(1, nr_rois1);
roi_counter = 1;

if save_original_roi_atlas_obj
    
    roi_atlases1 = cell(1, nr_rois1);
    
end

for label = 1:size(labels1,2)

            if roi_bilateral_idx1(label)

                roi_atlas_bilateral = select_atlas_subset(atlas1,labels1{label}, granularity1);

                roi_atlases1_flat{roi_counter} = select_atlas_subset(roi_atlas_bilateral.threshold(0.20),{'_L'},'flatten');
                roi_atlases1_flat{roi_counter}.atlas_name = [roi_names1{label} '_L'];
                
                if save_original_roi_atlas_obj
                    
                    roi_atlases1{roi_counter} = select_atlas_subset(roi_atlas_bilateral.threshold(0.20),{'_L'});
                    roi_atlases1{roi_counter}.atlas_name = [roi_names1{label} '_L'];
                    
                end

                    roi_counter = roi_counter + 1;

                roi_atlases1_flat{roi_counter} = select_atlas_subset(roi_atlas_bilateral.threshold(0.20),{'_R'},'flatten');
                roi_atlases1_flat{roi_counter}.atlas_name = [roi_names1{label} '_R'];
                
                if save_original_roi_atlas_obj
                    
                    roi_atlases1{roi_counter} = select_atlas_subset(roi_atlas_bilateral.threshold(0.20),{'_R'});
                    roi_atlases1{roi_counter}.atlas_name = [roi_names1{label} '_R'];
                    
                end

                    roi_counter = roi_counter + 1;

            else

                roi_atlases1_flat{roi_counter} = select_atlas_subset(atlas1.threshold(0.20),labels1{label}, granularity1, 'flatten');
                roi_atlases1_flat{roi_counter}.atlas_name = roi_names1{label};
                
                if save_original_roi_atlas_obj
                    
                    roi_atlases1{roi_counter} = select_atlas_subset(atlas1.threshold(0.20),labels1{label}, granularity1);
                    roi_atlases1{roi_counter}.atlas_name = roi_names1{label};
                    
                end
                    

                    roi_counter = roi_counter + 1;

            end
            
            clear roi_atlas_bilateral
            
end

clear roi_counter


%% SELECT REGIONS TO BE INCLUDED AT THE INTERMEDIATE LEVEL OF GRANULARITY
%--------------------------------------------------------------------------

% NOTE: this is level 'labels_3' in canlab2024

granularity2 = 'labels_3';
labels2 = {{'vmPFC'},{'hypothalamus'},{'VTA_PBP'}}; % cell array of cell arrays grouping labels that should be joined into one ROI
roi_names2 = {'vmPFC','hypothalamus','VTA'};
roi_bilateral_idx2 = [true false false];

nr_rois2 = ((size(roi_names2,2)*2) - (size(roi_names2,2) - sum(roi_bilateral_idx2)));

if ~isequal(numel(labels2), numel(roi_names2), numel(roi_bilateral_idx2))
    error(['Level 2: labels2 (%d), roi_names2 (%d) and roi_bilateral_idx2 (%d) must have the same ' ...
        'number of entries. Emptying a level means emptying all three; leaving a stale roi_bilateral_idx ' ...
        'behind makes nr_rois2 disagree with the labels actually present.'], ...
        numel(labels2), numel(roi_names2), numel(roi_bilateral_idx2));
end
roi_atlases2_flat = cell(1, nr_rois2);
roi_counter = 1;

if save_original_roi_atlas_obj
    
    roi_atlases2 = cell(1, nr_rois2);
    
end

for label = 1:size(labels2,2)

            if roi_bilateral_idx2(label)

                roi_atlas_bilateral = select_atlas_subset(atlas1,labels2{label}, granularity2);

                roi_atlases2_flat{roi_counter} = select_atlas_subset(roi_atlas_bilateral.threshold(0.20),{'_L'},'flatten');
                roi_atlases2_flat{roi_counter}.atlas_name = [roi_names2{label} '_L'];
                
                if save_original_roi_atlas_obj
                    
                    roi_atlases2{roi_counter} = select_atlas_subset(roi_atlas_bilateral.threshold(0.20),{'_L'});
                    roi_atlases2{roi_counter}.atlas_name = [roi_names2{label} '_L'];
                    
                end

                    roi_counter = roi_counter + 1;

                roi_atlases2_flat{roi_counter} = select_atlas_subset(roi_atlas_bilateral.threshold(0.20),{'_R'},'flatten');
                roi_atlases2_flat{roi_counter}.atlas_name = [roi_names2{label} '_R'];
                
                if save_original_roi_atlas_obj
                    
                    roi_atlases2{roi_counter} = select_atlas_subset(roi_atlas_bilateral.threshold(0.20),{'_R'});
                    roi_atlases2{roi_counter}.atlas_name = [roi_names2{label} '_R'];
                    
                end

                    roi_counter = roi_counter + 1;

            else

                roi_atlases2_flat{roi_counter} = select_atlas_subset(atlas1.threshold(0.20),labels2{label}, granularity2, 'flatten');
                roi_atlases2_flat{roi_counter}.atlas_name = roi_names2{label};
                
                if save_original_roi_atlas_obj
                    
                    roi_atlases2{roi_counter} = select_atlas_subset(atlas1.threshold(0.20),labels2{label}, granularity2);
                    roi_atlases2{roi_counter}.atlas_name = roi_names2{label};
                    
                end

                    roi_counter = roi_counter + 1;

            end
            
            clear roi_atlas_bilateral
            
end

clear roi_counter


%% SELECT REGIONS TO BE INCLUDED AT THE HIGHEST LEVEL OF GRANULARITY
%--------------------------------------------------------------------------

% NOTE: this is level 'labels_2' in canlab2024

granularity3 = 'labels_2';
labels3 = {{'Ctx_47m_L','Ctx_a47r_L','Ctx_47s_L','Ctx_47m_R','Ctx_a47r_R','Ctx_47s_R'},{'Ctx_a10p_L','Ctx_10pp_L','Ctx_11l_L','Ctx_13l_L','Ctx_OFC_L','Ctx_a10p_R','Ctx_10pp_R','Ctx_11l_R','Ctx_13l_R','Ctx_OFC_R'}}; % cell array of cell arrays grouping labels that should be joined into one ROI
roi_names3 = {'lOFC','mOFC'};
roi_bilateral_idx3 = [true true];

nr_rois3 = ((size(roi_names3,2)*2) - (size(roi_names3,2) - sum(roi_bilateral_idx3)));

if ~isequal(numel(labels3), numel(roi_names3), numel(roi_bilateral_idx3))
    error(['Level 3: labels3 (%d), roi_names3 (%d) and roi_bilateral_idx3 (%d) must have the same ' ...
        'number of entries. Emptying a level means emptying all three; leaving a stale roi_bilateral_idx ' ...
        'behind makes nr_rois3 disagree with the labels actually present.'], ...
        numel(labels3), numel(roi_names3), numel(roi_bilateral_idx3));
end
roi_atlases3_flat = cell(1, nr_rois3);
roi_counter = 1;

if save_original_roi_atlas_obj
    
    roi_atlases3 = cell(1, nr_rois3);
    
end

for label = 1:size(labels3,2)

            if roi_bilateral_idx3(label)

                roi_atlas_bilateral = select_atlas_subset(atlas1,labels3{label}, granularity3);

                roi_atlases3_flat{roi_counter} = select_atlas_subset(roi_atlas_bilateral.threshold(0.20),{'_L'},'flatten');
                roi_atlases3_flat{roi_counter}.atlas_name = [roi_names3{label} '_L'];
                
                if save_original_roi_atlas_obj
                    
                    roi_atlases3{roi_counter} = select_atlas_subset(roi_atlas_bilateral.threshold(0.20),{'_L'});
                    roi_atlases3{roi_counter}.atlas_name = [roi_names3{label} '_L'];
                    
                end

                    roi_counter = roi_counter + 1;

                roi_atlases3_flat{roi_counter} = select_atlas_subset(roi_atlas_bilateral.threshold(0.20),{'_R'},'flatten');
                roi_atlases3_flat{roi_counter}.atlas_name = [roi_names3{label} '_R'];
                
                if save_original_roi_atlas_obj
                    
                    roi_atlases3{roi_counter} = select_atlas_subset(roi_atlas_bilateral.threshold(0.20),{'_R'});
                    roi_atlases3{roi_counter}.atlas_name = [roi_names3{label} '_R'];
                    
                end

                    roi_counter = roi_counter + 1;

            else

                roi_atlases3_flat{roi_counter} = select_atlas_subset(atlas1.threshold(0.20),labels3{label}, granularity3, 'flatten');
                roi_atlases3_flat{roi_counter}.atlas_name = roi_names3{label};
                
                if save_original_roi_atlas_obj
                    
                    roi_atlases3{roi_counter} = select_atlas_subset(atlas1.threshold(0.20),labels3{label}, granularity3);
                    roi_atlases3{roi_counter}.atlas_name = roi_names3{label};
                    
                end

                    roi_counter = roi_counter + 1;

            end
            
            clear roi_atlas_bilateral
            
end

clear roi_counter


% Merge the cell arrays with atlas objects
% -------------------------------------------------------------------------

roi_atlases_flat = [roi_atlases1_flat,roi_atlases2_flat,roi_atlases3_flat];

    if save_original_roi_atlas_obj
        
       roi_atlases = [roi_atlases1,roi_atlases2,roi_atlases3];
       
    end


% Make the flat rois mutually exclusive
% -------------------------------------------------------------------------

% NOTE: in a probabilistic atlas like canlab2024, rois made of DIFFERENT parcels still
% share border voxels where both exceed the probability threshold. Each shared
% voxel goes to the roi with the highest probability. Voxels bordering on
% regions outside the roi set are not touched, so the union stays the same.

for r = 1:size(roi_atlases_flat,2)
    if ~any(full(roi_atlases_flat{r}.probability_maps(:)) > 0)
        error('roi %s has no voxels: its labels match nothing in the atlas at the granularity level requested', roi_atlases_flat{r}.atlas_name);
    end
end

for r = 2:size(roi_atlases_flat,2)
    if compare_space(roi_atlases_flat{1}, roi_atlases_flat{r}) ~= 0 % only if rois come from different atlases
        roi_atlases_flat{r} = resample_space(roi_atlases_flat{r}, roi_atlases_flat{1});
    end
end

roi_probs = cell2mat(cellfun(@(x) full(double(x.probability_maps)), roi_atlases_flat, 'UniformOutput', false));
is_shared = sum(roi_probs > 0, 2) > 1;
[~, winning_roi] = max(roi_probs, [], 2);

fprintf('\n%d voxels shared between rois, assigned to the most probable roi\n', sum(is_shared));

for r = 1:size(roi_atlases_flat,2)

    lost = is_shared & roi_probs(:,r) > 0 & winning_roi ~= r;

    if all(lost | roi_probs(:,r) == 0)
        error('roi %s has no voxels left after resolving overlap: its labels are probably nested in another roi', roi_atlases_flat{r}.atlas_name);
    end

    if sum(lost) > 0.5 * sum(roi_probs(:,r) > 0)
        warning('roi %s loses more than half of its voxels to other rois: check whether its labels are partly nested in another roi', roi_atlases_flat{r}.atlas_name);
    end

    roi_atlases_flat{r}.probability_maps(lost,:) = 0;
    roi_atlases_flat{r}.dat(lost) = 0;

    fprintf('%s: %d voxels, %d given to another roi\n', roi_atlases_flat{r}.atlas_name, sum(roi_probs(:,r) > 0) - sum(lost), sum(lost));

end

clear r lost


% Save your roi atlas objects in maskdir
%--------------------------------------------------------------------------

savefilenamedata = fullfile(maskdir,[roi_modelname '_rois_' roi_set_name '.mat']); % saves cell array with roi atlas objects as .mat file

if save_original_roi_atlas_obj
    
    save(savefilenamedata, 'roi_atlases', 'roi_atlases_flat', '-v7.3');
    fprintf('\nSaved roi atlas objects\n');
    
else 
    
    save(savefilenamedata, 'roi_atlases_flat', '-v7.3');
    fprintf('\nSaved roi atlas objects\n');
    
end

if write_roi2nii
    
    for r = 1:size(roi_atlases_flat,2)
        
        saveroinamedata = fullfile(maskdir,[roi_atlases_flat{r}.atlas_name '.nii']);
        write(roi_atlases_flat{r},'fname',saveroinamedata);
        clear saveroinamedata
        
    end
    
end


% Create montage of ROIs
%--------------------------------------------------------------------------

roi_atlas = roi_atlases_flat{1};
roi_atlas.atlas_name = 'combined_roi_atlas';
roi_atlas.labels{1} = roi_atlases_flat{1}.atlas_name;
      
roi = 2;
    
    while roi < (size(roi_atlases_flat,2) + 1)
        
        roi_atlas = merge_atlases(roi_atlas, roi_atlases_flat{roi},'noreplace');
%           'noreplace' makes no difference here, as the rois were made
%           mutually exclusive above

        roi_atlas.labels{roi} = roi_atlases_flat{roi}.atlas_name;
        
        roi = roi+1;
        
    end
    
    if ~isequal(double(unique(roi_atlas.dat(roi_atlas.dat > 0)))', 1:size(roi_atlases_flat,2))
        error('combined roi atlas has missing labels: at least one roi was emptied in the merge');
    end
    
    if save_combined_roi_atlas_obj
        savecombinedfilenamedata = fullfile(maskdir,[roi_modelname '_combined' roi_set_name '.mat']);
        save(savecombinedfilenamedata, 'roi_atlas', '-v7.3');
        fprintf('\nSaved combined roi atlas object\n');
    end
    
    if write_combinedroi2nii
        savecombinedroinamedata = fullfile(maskdir,['combined_' roi_set_name '.nii']);
        write(roi_atlas,'fname',savecombinedroinamedata);
    end
    
cmap2cell = scn_standard_colors(size(roi_atlas.labels,2));
cmap2 = zeros(size(roi_atlas.labels,2),3);

    for color = 1:size(cmap2cell,2)
        cmap2(color,:) = cmap2cell{color};
    end

figure;
o2 = canlab_results_fmridisplay([], 'compact');
o2 = addblobs(o2, atlas2region(roi_atlas),'indexmap',cmap2,'interp','nearest');
o2 = title_montage(o2, 5, 'atlas used for extraction of roi averages');
set(gcf,'WindowState','maximized');
drawnow,snapnow;

clear o2

