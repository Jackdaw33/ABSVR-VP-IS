%% calculate the distance between Samples to its nearest points in feature space
%% only for RBF kernel
function [dist_points,idx_nearest] = DisPoint_calculator(MCSVM,x_unlabelled,Xtrain)
    EDist = single(pdist2(x_unlabelled,Xtrain,'euclidean'));
    [dist_points,idx_nearest] = min(EDist,[],2);      %index of the nearest point of ith sample
end