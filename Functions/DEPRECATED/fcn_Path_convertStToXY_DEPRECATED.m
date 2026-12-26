function [X,Y] = ...
    fcn_Path_convertStToXY_DEPRECATED(path,point,varargin)
% fcn_Path_convertStToXY_DEPRECATED
% Given a path used to define Station-transverse (St) coordinates, this
% function converts St coordinates into XY cartesian coordinates.
%
% DEPRECATED: use fcn_Path_convertSt2XY instead, which this function calls.
%
% FORMAT:
%
%    [X,Y] = fcn_Path_convertStToXY_DEPRECATED(path, point, (flag_rounding_type), (fig_num))
%
% INPUTS:
%
%      path: a Nx2 vector of [X Y] path points, where N is the number of
%      points the points on the path, with N >= 2.
%
%      point: a Mx2 vector containing the [S t] coordinates of the points
%
%      (OPTIONAL INPUTS)
%      flag_rounding_type: a flag to indicate which type of projection is
%      used, from 1 to 4. See fcn_Path_convertSt2XY.
%
%     fig_num: a figure number to plot results, or -1 for fast mode. See
%     fcn_Path_convertSt2XY.
%
% OUTPUTS:
%
%      X, Y: Mx1 vectors, the XY coordinates of the points
%
% DEPENDENCIES:
%
%     fcn_Path_convertSt2XY
%
% This function was written on 2020_10_10 by S. Brennan
% Questions or comments? sbrennan@psu.edu

% Revision history:
%     2020_10_10 - first write of the code
%     2020_11_10 to 2023_05_02 - changes made to the function that this was
%     copied from, which snaps points to a path
%     2026_12_26 - S. Brennan (drafted with Claude)
%     -- The function could not run: a variable was missing, and X and Y were
%     never calculated. It now calls fcn_Path_convertSt2XY

flag_rounding_type = [];
if 3 <= nargin
    flag_rounding_type = varargin{1};
end
fig_num = [];
if 4 <= nargin
    fig_num = varargin{2};
end

XY = fcn_Path_convertSt2XY(path, point, flag_rounding_type, fig_num);
X = XY(:,1);
Y = XY(:,2);
end % Ends the function
