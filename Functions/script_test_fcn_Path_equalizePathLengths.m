% script_test_fcn_Path_equalizePathLengths
% Tests the function: fcn_Path_equalizePathLengths

% Revision history
% 2025_06_26 - Sean Brennan
% - first write of the code
% 2026_12_27 - S. Brennan (drafted with Claude)
% - Added BUG cases 90103 to 90105, for 3D paths
% 2026_12_27 by S. Brennan (drafted with Claude)
% - Added TEST case 29001, for inputs that no case had tried

close all;


%% BASIC CALL: Very simple example where first segment is reference
figNum = 10001;
titleString = sprintf('BASIC CALL: Very simple example where first segment is reference');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

cellArrayOfUnequalPaths{1,1} = [1 4; 10 4];
cellArrayOfUnequalPaths{2,1} = [0 2; 7 2];
cellArrayOfUnequalPaths{3,1} = [3 0; 6 0];

[cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = fcn_Path_equalizePathLengths(cellArrayOfUnequalPaths,(figNum));

title(titleString, 'Interpreter','none');

% Check variable types
assert(iscell(cellArrayOfEqualizedPaths));
assert(isnumeric(leastExtensionIndex));
assert(isnumeric(bestStartIndex));
assert(isnumeric(bestEndIndex));

% Check variable sizes
% Show that the cell array has same number of paths after extensions
assert(isequal(size(cellArrayOfEqualizedPaths),[length(cellArrayOfUnequalPaths) 1]));
% Show extensions make the cell array longer
for ith_cell = 1:length(cellArrayOfUnequalPaths)
    assert(length(cellArrayOfEqualizedPaths{ith_cell}(:,1))>=length(cellArrayOfUnequalPaths{ith_cell}(:,1)))
end
assert(isequal(size(leastExtensionIndex),[1 1]));
assert(isequal(size(bestStartIndex),[1 1]));
assert(isequal(size(bestEndIndex),[1 1]));

% Check variable values
assert(isequal(cellArrayOfEqualizedPaths{1},[0 4; cellArrayOfUnequalPaths{1}]));
assert(isequal(cellArrayOfEqualizedPaths{2},[cellArrayOfUnequalPaths{2}; 10 2]));
assert(isequal(cellArrayOfEqualizedPaths{3},[0 0; cellArrayOfUnequalPaths{3}; 10 0]));
assert(isequal(leastExtensionIndex,1));
assert(isequal(bestStartIndex,2));
assert(isequal(bestEndIndex,1));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC CALL: Very simple example where second segment is reference
figNum = 10002;
titleString = sprintf('BASIC CALL: Very simple example where second segment is reference');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

cellArrayOfUnequalPaths{1,1} = [0 4; 7 4];
cellArrayOfUnequalPaths{2,1} = [1 2; 10 2];
cellArrayOfUnequalPaths{3,1} = [3 0; 6 0];

[cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = fcn_Path_equalizePathLengths(cellArrayOfUnequalPaths,(figNum));

title(titleString, 'Interpreter','none');

% Check variable types
assert(iscell(cellArrayOfEqualizedPaths));
assert(isnumeric(leastExtensionIndex));
assert(isnumeric(bestStartIndex));
assert(isnumeric(bestEndIndex));

% Check variable sizes
% Show that the cell array has same number of paths after extensions
assert(isequal(size(cellArrayOfEqualizedPaths),[length(cellArrayOfUnequalPaths) 1]));
% Show extensions make the cell array longer
for ith_cell = 1:length(cellArrayOfUnequalPaths)
    assert(length(cellArrayOfEqualizedPaths{ith_cell}(:,1))>=length(cellArrayOfUnequalPaths{ith_cell}(:,1)))
end
assert(isequal(size(leastExtensionIndex),[1 1]));
assert(isequal(size(bestStartIndex),[1 1]));
assert(isequal(size(bestEndIndex),[1 1]));

% Check variable values
assert(isequal(cellArrayOfEqualizedPaths{1},[cellArrayOfUnequalPaths{1}; 10 4]));
assert(isequal(cellArrayOfEqualizedPaths{2},[0 2; cellArrayOfUnequalPaths{2}]));
assert(isequal(cellArrayOfEqualizedPaths{3},[0 0; cellArrayOfUnequalPaths{3}; 10 0]));
assert(isequal(leastExtensionIndex,2));
assert(isequal(bestStartIndex,1));
assert(isequal(bestEndIndex,2));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC CALL: Very simple example where third segment is reference
figNum = 10003;
titleString = sprintf('BASIC CALL: Very simple example where third segment is reference');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

cellArrayOfUnequalPaths{1,1} = [0 4; 7 4];
cellArrayOfUnequalPaths{2,1} = [3 2; 6 2];
cellArrayOfUnequalPaths{3,1} = [1 0; 10 0];

[cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = fcn_Path_equalizePathLengths(cellArrayOfUnequalPaths,(figNum));

title(titleString, 'Interpreter','none');

% Check variable types
assert(iscell(cellArrayOfEqualizedPaths));
assert(isnumeric(leastExtensionIndex));
assert(isnumeric(bestStartIndex));
assert(isnumeric(bestEndIndex));

% Check variable sizes
% Show that the cell array has same number of paths after extensions
assert(isequal(size(cellArrayOfEqualizedPaths),[length(cellArrayOfUnequalPaths) 1]));
% Show extensions make the cell array longer
for ith_cell = 1:length(cellArrayOfUnequalPaths)
    assert(length(cellArrayOfEqualizedPaths{ith_cell}(:,1))>=length(cellArrayOfUnequalPaths{ith_cell}(:,1)))
end
assert(isequal(size(leastExtensionIndex),[1 1]));
assert(isequal(size(bestStartIndex),[1 1]));
assert(isequal(size(bestEndIndex),[1 1]));

% Check variable values
assert(isequal(cellArrayOfEqualizedPaths{1},[cellArrayOfUnequalPaths{1}; 10 4]));
assert(isequal(cellArrayOfEqualizedPaths{2},[0 2; cellArrayOfUnequalPaths{2}; 10 2]));
assert(isequal(cellArrayOfEqualizedPaths{3},[0 0; cellArrayOfUnequalPaths{3}]));
assert(isequal(leastExtensionIndex,3));
assert(isequal(bestStartIndex,1));
assert(isequal(bestEndIndex,3));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC CALL: Angled paths
figNum = 10004;
titleString = sprintf('BASIC CALL: Angled paths');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

cellArrayOfUnequalPaths{1,1} = [1 4; 10 6];
cellArrayOfUnequalPaths{2,1} = [0 2; 7 2];
cellArrayOfUnequalPaths{3,1} = [3 0; 6 -1];

[cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = fcn_Path_equalizePathLengths(cellArrayOfUnequalPaths,(figNum));

title(titleString, 'Interpreter','none');

% Check variable types
assert(iscell(cellArrayOfEqualizedPaths));
assert(isnumeric(leastExtensionIndex));
assert(isnumeric(bestStartIndex));
assert(isnumeric(bestEndIndex));

% Check variable sizes
% Show that the cell array has same number of paths after extensions
assert(isequal(size(cellArrayOfEqualizedPaths),[length(cellArrayOfUnequalPaths) 1]));
% Show extensions make the cell array longer
for ith_cell = 1:length(cellArrayOfUnequalPaths)
    assert(length(cellArrayOfEqualizedPaths{ith_cell}(:,1))>=length(cellArrayOfUnequalPaths{ith_cell}(:,1)))
end
assert(isequal(size(leastExtensionIndex),[1 1]));
assert(isequal(size(bestStartIndex),[1 1]));
assert(isequal(size(bestEndIndex),[1 1]));

% Check variable values
% assert(isequal(cellArrayOfEqualizedPaths{1},[0 4; cellArrayOfUnequalPaths{1}]));
% assert(isequal(cellArrayOfEqualizedPaths{2},[cellArrayOfUnequalPaths{2}; 10 2]));
% assert(isequal(cellArrayOfEqualizedPaths{3},[0 0; cellArrayOfUnequalPaths{3}; 10 0]));
assert(isequal(leastExtensionIndex,1));
assert(isequal(bestStartIndex,2));
assert(isequal(bestEndIndex,1));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC CALL: Multisegmented, angled paths
figNum = 10005;
titleString = sprintf('BASIC CALL: Multisegmented, angled paths');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

cellArrayOfUnequalPaths{1,1} = [-5 3; 1 4; 10 6];
cellArrayOfUnequalPaths{2,1} = [-6 5; 0 2; 7 2];
cellArrayOfUnequalPaths{3,1} = [-4 1; 3 0; 6 -1];

[cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = fcn_Path_equalizePathLengths(cellArrayOfUnequalPaths,(figNum));

title(titleString, 'Interpreter','none');

% Check variable types
assert(iscell(cellArrayOfEqualizedPaths));
assert(isnumeric(leastExtensionIndex));
assert(isnumeric(bestStartIndex));
assert(isnumeric(bestEndIndex));

% Check variable sizes
% Show that the cell array has same number of paths after extensions
assert(isequal(size(cellArrayOfEqualizedPaths),[length(cellArrayOfUnequalPaths) 1]));
% Show extensions make the cell array longer
for ith_cell = 1:length(cellArrayOfUnequalPaths)
    assert(length(cellArrayOfEqualizedPaths{ith_cell}(:,1))>=length(cellArrayOfUnequalPaths{ith_cell}(:,1)))
end
assert(isequal(size(leastExtensionIndex),[1 1]));
assert(isequal(size(bestStartIndex),[1 1]));
assert(isequal(size(bestEndIndex),[1 1]));

% Check variable values
% assert(isequal(cellArrayOfEqualizedPaths{1},[0 4; cellArrayOfUnequalPaths{1}]));
% assert(isequal(cellArrayOfEqualizedPaths{2},[cellArrayOfUnequalPaths{2}; 10 2]));
% assert(isequal(cellArrayOfEqualizedPaths{3},[0 0; cellArrayOfUnequalPaths{3}; 10 0]));
assert(isequal(leastExtensionIndex,1));
assert(isequal(bestStartIndex,2));
assert(isequal(bestEndIndex,1));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC CALL: Best end is not same as least changed
figNum = 10006;
titleString = sprintf('BASIC CALL: Best end is not same as least changed');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

cellArrayOfUnequalPaths{1,1} = [0 5; 0 10];
cellArrayOfUnequalPaths{2,1} = [2 0; 2 9];
cellArrayOfUnequalPaths{3,1} = [4 1; 4 7];

[cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = fcn_Path_equalizePathLengths(cellArrayOfUnequalPaths,(figNum));

title(titleString, 'Interpreter','none');

% Check variable types
assert(iscell(cellArrayOfEqualizedPaths));
assert(isnumeric(leastExtensionIndex));
assert(isnumeric(bestStartIndex));
assert(isnumeric(bestEndIndex));

% Check variable sizes
% Show that the cell array has same number of paths after extensions
assert(isequal(size(cellArrayOfEqualizedPaths),[length(cellArrayOfUnequalPaths) 1]));
% Show extensions make the cell array longer
for ith_cell = 1:length(cellArrayOfUnequalPaths)
    assert(length(cellArrayOfEqualizedPaths{ith_cell}(:,1))>=length(cellArrayOfUnequalPaths{ith_cell}(:,1)))
end
assert(isequal(size(leastExtensionIndex),[1 1]));
assert(isequal(size(bestStartIndex),[1 1]));
assert(isequal(size(bestEndIndex),[1 1]));

% Check variable values
assert(isequal(cellArrayOfEqualizedPaths{1},[0 0; cellArrayOfUnequalPaths{1}]));
assert(isequal(cellArrayOfEqualizedPaths{2},[cellArrayOfUnequalPaths{2}; 2 10]));
assert(isequal(cellArrayOfEqualizedPaths{3},[4 0; cellArrayOfUnequalPaths{3}; 4 10]));
assert(isequal(leastExtensionIndex,2));
assert(isequal(bestStartIndex,2));
assert(isequal(bestEndIndex,1));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BASIC CALL: No ends hit each other
figNum = 10007;
titleString = sprintf('BASIC CALL: No ends hit each other');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

cellArrayOfUnequalPaths{1,1} = [0 5; 0 10; -0.5 10.9];
cellArrayOfUnequalPaths{2,1} = [2 0; 2 10; 2 11];
cellArrayOfUnequalPaths{3,1} = [4 1; 4 10; 4.5 10.9];

[cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = fcn_Path_equalizePathLengths(cellArrayOfUnequalPaths,(figNum));

title(titleString, 'Interpreter','none');

% Check variable types
assert(iscell(cellArrayOfEqualizedPaths));
assert(isnumeric(leastExtensionIndex));
assert(isnumeric(bestStartIndex));
assert(isnumeric(bestEndIndex));

% Check variable sizes
% Show that the cell array has same number of paths after extensions
assert(isequal(size(cellArrayOfEqualizedPaths),[length(cellArrayOfUnequalPaths) 1]));
% Show extensions make the cell array longer
for ith_cell = 1:length(cellArrayOfUnequalPaths)
    assert(length(cellArrayOfEqualizedPaths{ith_cell}(:,1))>=length(cellArrayOfUnequalPaths{ith_cell}(:,1)))
end
assert(isequal(size(leastExtensionIndex),[1 1]));
assert(isequal(size(bestStartIndex),[1 1]));
assert(isequal(size(bestEndIndex),[1 1]));

% Check variable values
assert(isequal(round(cellArrayOfEqualizedPaths{1},4),round([0 0; cellArrayOfUnequalPaths{1}(1:end,:); -0.5556   11.000],4)));
assert(isequal(round(cellArrayOfEqualizedPaths{2},4),round([cellArrayOfUnequalPaths{2}],4)));
assert(isequal(round(cellArrayOfEqualizedPaths{3},4),round([4 0; cellArrayOfUnequalPaths{3}; 4.5556   11.0000],4)));
assert(isequal(leastExtensionIndex,2));
assert(isequal(bestStartIndex,2));
assert(isequal(bestEndIndex,2));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% BASIC CALL: All ends hit each other
figNum = 10008;
titleString = sprintf('BASIC CALL: All ends hit each other');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

cellArrayOfUnequalPaths{1,1} = [0 5; 0 10; 0.5 11.1];
cellArrayOfUnequalPaths{2,1} = [2 0; 2 10; 2 11];
cellArrayOfUnequalPaths{3,1} = [4 1; 4 10; 3.5 11.1];

[cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = fcn_Path_equalizePathLengths(cellArrayOfUnequalPaths,(figNum));

title(titleString, 'Interpreter','none');

% Check variable types
assert(iscell(cellArrayOfEqualizedPaths));
assert(isnumeric(leastExtensionIndex));
assert(isnumeric(bestStartIndex));
assert(isnumeric(bestEndIndex));

% Check variable sizes
% Show that the cell array has same number of paths after extensions
assert(isequal(size(cellArrayOfEqualizedPaths),[length(cellArrayOfUnequalPaths) 1]));
% Show extensions make the cell array longer
for ith_cell = 1:length(cellArrayOfUnequalPaths)
    assert(length(cellArrayOfEqualizedPaths{ith_cell}(:,1))>=length(cellArrayOfUnequalPaths{ith_cell}(:,1)))
end
assert(isequal(size(leastExtensionIndex),[1 1]));
assert(isequal(size(bestStartIndex),[1 1]));
assert(isequal(size(bestEndIndex),[1 1]));

% Check variable values
assert(isequal(round(cellArrayOfEqualizedPaths{1},4),round([0 0; cellArrayOfUnequalPaths{1}(1:end-1,:); 0.4545   11.000],4)));
assert(isequal(round(cellArrayOfEqualizedPaths{2},4),round([cellArrayOfUnequalPaths{2}],4)));
assert(isequal(round(cellArrayOfEqualizedPaths{3},4),round([4 0; cellArrayOfUnequalPaths{3}(1:end-1,:); 3.5455   11.0000],4)));
assert(isequal(leastExtensionIndex,2));
assert(isequal(bestStartIndex,2));
assert(isequal(bestEndIndex,2));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% BASIC CALL: Two of three ends hit each other
figNum = 10009;
titleString = sprintf('BASIC CALL: Two of three ends hit each other');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

cellArrayOfUnequalPaths{1,1} = [0 5; 0 10; -0.5 10.9]; % Does not hit any
cellArrayOfUnequalPaths{2,1} = [2 0; 2 10; 2 11]; % Does not hit any
cellArrayOfUnequalPaths{3,1} = [4 1; 4 10; 4 10.9]; % Hits all

[cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = fcn_Path_equalizePathLengths(cellArrayOfUnequalPaths,(figNum));

title(titleString, 'Interpreter','none');

% Check variable types
assert(iscell(cellArrayOfEqualizedPaths));
assert(isnumeric(leastExtensionIndex));
assert(isnumeric(bestStartIndex));
assert(isnumeric(bestEndIndex));

% Check variable sizes
% Show that the cell array has same number of paths after extensions
assert(isequal(size(cellArrayOfEqualizedPaths),[length(cellArrayOfUnequalPaths) 1]));
% Show extensions make the cell array longer
for ith_cell = 1:length(cellArrayOfUnequalPaths)
    assert(length(cellArrayOfEqualizedPaths{ith_cell}(:,1))>=length(cellArrayOfUnequalPaths{ith_cell}(:,1)))
end
assert(isequal(size(leastExtensionIndex),[1 1]));
assert(isequal(size(bestStartIndex),[1 1]));
assert(isequal(size(bestEndIndex),[1 1]));

% Check variable values
assert(isequal(round(cellArrayOfEqualizedPaths{1},4),round([0 0; cellArrayOfUnequalPaths{1}(1:end,:); -0.5556   11.0000],4)));
assert(isequal(round(cellArrayOfEqualizedPaths{2},4),round([cellArrayOfUnequalPaths{2}],4)));
assert(isequal(round(cellArrayOfEqualizedPaths{3},4),round([4 0; cellArrayOfUnequalPaths{3}(1:end-1,:); 4.000   11.0000],4)));
assert(isequal(leastExtensionIndex,2));
assert(isequal(bestStartIndex,2));
assert(isequal(bestEndIndex,2));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% ADVANCED CALL: using a realistic test path
figNum = 20001;
titleString = sprintf('ADVANCED CALL: using a realistic test path');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

cellArrayOfUnequalPaths = fcn_INTERNAL_loadData;

[cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = fcn_Path_equalizePathLengths(cellArrayOfUnequalPaths,(figNum));

title(titleString, 'Interpreter','none');

% Check variable types
assert(iscell(cellArrayOfEqualizedPaths));
assert(isnumeric(leastExtensionIndex));
assert(isnumeric(bestStartIndex));
assert(isnumeric(bestEndIndex));

% Check variable sizes
% Show that the cell array has same number of paths after extensions
assert(isequal(size(cellArrayOfEqualizedPaths),[length(cellArrayOfUnequalPaths) 1]));
% Show extensions make the cell array longer
for ith_cell = 1:length(cellArrayOfUnequalPaths)
    assert(length(cellArrayOfEqualizedPaths{ith_cell}(:,1))>=length(cellArrayOfUnequalPaths{ith_cell}(:,1)))
end
assert(isequal(size(leastExtensionIndex),[1 1]));
assert(isequal(size(bestStartIndex),[1 1]));
assert(isequal(size(bestEndIndex),[1 1]));

% Check variable values
% assert(isequal(cellArrayOfEqualizedPaths{1},[0 4; cellArrayOfUnequalPaths{1}]));
% assert(isequal(cellArrayOfEqualizedPaths{2},[cellArrayOfUnequalPaths{2}; 10 2]));
% assert(isequal(cellArrayOfEqualizedPaths{3},[0 0; cellArrayOfUnequalPaths{3}; 10 0]));
assert(isequal(leastExtensionIndex,2));
assert(isequal(bestStartIndex,1));
assert(isequal(bestEndIndex,2));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));


%% TEST case 29001 - a longer path beside a shorter one, and paths that do not overlap
equalized = fcn_Path_equalizePathLengths({[0 0; 10 0],[0 1; 10 1; 12 1]});
assert(max(abs(equalized{1}(end,:) - [12 0]))<1E-10 && max(abs(equalized{2}(end,:) - [12 1]))<1E-10);

% One path lies completely beyond the other: there is no good answer, so there
% must be a warning
lastwarn('');
fcn_Path_equalizePathLengths({[0 0; 10 0],[12 1; 20 1]});
assert(contains(lastwarn,'completely beyond'));

%% Fast Mode Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ______        _     __  __           _        _______        _
% |  ____|      | |   |  \/  |         | |      |__   __|      | |
% | |__ __ _ ___| |_  | \  / | ___   __| | ___     | | ___  ___| |_ ___
% |  __/ _` / __| __| | |\/| |/ _ \ / _` |/ _ \    | |/ _ \/ __| __/ __|
% | | | (_| \__ \ |_  | |  | | (_) | (_| |  __/    | |  __/\__ \ |_\__ \
% |_|  \__,_|___/\__| |_|  |_|\___/ \__,_|\___|    |_|\___||___/\__|___/
%
%
% See: http://patorjk.com/software/taag/#p=display&f=Big&t=Fast%20Mode%20Tests
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figures start with 8

close all;
fprintf(1,'Figure: 8XXXXXX: FAST mode cases\n');

%% Basic example - NO FIGURE
figNum = 80001;
fprintf(1,'Figure: %.0f: Demo of fast mode, empty figNum\n',figNum);
figure(figNum); close(figNum);

cellArrayOfUnequalPaths{1,1} = [0 4; 7 4];
cellArrayOfUnequalPaths{2,1} = [3 2; 6 2];
cellArrayOfUnequalPaths{3,1} = [1 0; 10 0];

[cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = fcn_Path_equalizePathLengths(cellArrayOfUnequalPaths,([]));

% Check variable types
assert(iscell(cellArrayOfEqualizedPaths));
assert(isnumeric(leastExtensionIndex));
assert(isnumeric(bestStartIndex));
assert(isnumeric(bestEndIndex));

% Check variable sizes
% Show that the cell array has same number of paths after extensions
assert(isequal(size(cellArrayOfEqualizedPaths),[length(cellArrayOfUnequalPaths) 1]));
% Show extensions make the cell array longer
for ith_cell = 1:length(cellArrayOfUnequalPaths)
    assert(length(cellArrayOfEqualizedPaths{ith_cell}(:,1))>=length(cellArrayOfUnequalPaths{ith_cell}(:,1)))
end
assert(isequal(size(leastExtensionIndex),[1 1]));
assert(isequal(size(bestStartIndex),[1 1]));
assert(isequal(size(bestEndIndex),[1 1]));

% Check variable values
assert(isequal(cellArrayOfEqualizedPaths{1},[cellArrayOfUnequalPaths{1}; 10 4]));
assert(isequal(cellArrayOfEqualizedPaths{2},[0 2; cellArrayOfUnequalPaths{2}; 10 2]));
assert(isequal(cellArrayOfEqualizedPaths{3},[0 0; cellArrayOfUnequalPaths{3}]));
assert(isequal(leastExtensionIndex,3));
assert(isequal(bestStartIndex,1));
assert(isequal(bestEndIndex,3));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Basic fast mode - NO FIGURE, FAST MODE
figNum = 80002;
fprintf(1,'Figure: %.0f: Demo of fast mode, figNum=-1\n',figNum);
figure(figNum); close(figNum);

cellArrayOfUnequalPaths{1,1} = [0 4; 7 4];
cellArrayOfUnequalPaths{2,1} = [3 2; 6 2];
cellArrayOfUnequalPaths{3,1} = [1 0; 10 0];

[cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = fcn_Path_equalizePathLengths(cellArrayOfUnequalPaths,(-1));

% Check variable types
assert(iscell(cellArrayOfEqualizedPaths));
assert(isnumeric(leastExtensionIndex));
assert(isnumeric(bestStartIndex));
assert(isnumeric(bestEndIndex));

% Check variable sizes
% Show that the cell array has same number of paths after extensions
assert(isequal(size(cellArrayOfEqualizedPaths),[length(cellArrayOfUnequalPaths) 1]));
% Show extensions make the cell array longer
for ith_cell = 1:length(cellArrayOfUnequalPaths)
    assert(length(cellArrayOfEqualizedPaths{ith_cell}(:,1))>=length(cellArrayOfUnequalPaths{ith_cell}(:,1)))
end
assert(isequal(size(leastExtensionIndex),[1 1]));
assert(isequal(size(bestStartIndex),[1 1]));
assert(isequal(size(bestEndIndex),[1 1]));

% Check variable values
assert(isequal(cellArrayOfEqualizedPaths{1},[cellArrayOfUnequalPaths{1}; 10 4]));
assert(isequal(cellArrayOfEqualizedPaths{2},[0 2; cellArrayOfUnequalPaths{2}; 10 2]));
assert(isequal(cellArrayOfEqualizedPaths{3},[0 0; cellArrayOfUnequalPaths{3}]));
assert(isequal(leastExtensionIndex,3));
assert(isequal(bestStartIndex,1));
assert(isequal(bestEndIndex,3));

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% Compare speeds of pre-calculation versus post-calculation versus a fast variant
figNum = 80003;
fprintf(1,'Figure: %.0f: Fast mode comparisons\n',figNum);
figure(figNum);
close(figNum);

cellArrayOfUnequalPaths{1,1} = [0 4; 7 4];
cellArrayOfUnequalPaths{2,1} = [3 2; 6 2];
cellArrayOfUnequalPaths{3,1} = [1 0; 10 0];


Niterations = 50;

% Do calculation without pre-calculation
tic;
for ith_test = 1:Niterations
    % Call the function
    [cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = fcn_Path_equalizePathLengths(cellArrayOfUnequalPaths,([])); %#ok<ASGLU>
end
slow_method = toc;

% Do calculation with pre-calculation, FAST_MODE on
tic;
for ith_test = 1:Niterations
    % Call the function
    [cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = fcn_Path_equalizePathLengths(cellArrayOfUnequalPaths,(-1)); %#ok<ASGLU>
end
fast_method = toc;

% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));

% Plot results as bar chart
figure(373737);
clf;
hold on;

X = categorical({'Normal mode','Fast mode'});
X = reordercats(X,{'Normal mode','Fast mode'}); % Forces bars to appear in this exact order, not alphabetized
Y = [slow_method fast_method ]*1000/Niterations;
bar(X,Y)
ylabel('Execution time (Milliseconds)')


% Make sure plot did NOT open up
figHandles = get(groot, 'Children');
assert(~any(figHandles==figNum));


%% BUG cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%  ____  _    _  _____
% |  _ \| |  | |/ ____|
% | |_) | |  | | |  __    ___ __ _ ___  ___  ___
% |  _ <| |  | | | |_ |  / __/ _` / __|/ _ \/ __|
% | |_) | |__| | |__| | | (_| (_| \__ \  __/\__ \
% |____/ \____/ \_____|  \___\__,_|___/\___||___/
%
% See: http://patorjk.com/software/taag/#p=display&v=0&f=Big&t=BUG%20cases
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% All bug case figures start with the number 9

close all;
fprintf(1,'Figure: 9XXXXXX: BUG mode cases\n');

%% Bug found when processing HSOV data
figNum = 90001;
titleString = sprintf('BUG mode: Bug found when processing HSOV data');
fprintf(1,'Figure %.0f: %s\n',figNum, titleString);
figure(figNum); clf;

load('testData1_fcn_Path_equalizePathLengths','cellArrayOfPaths');
cellArrayOfUnequalPaths = cellArrayOfPaths;

[cellArrayOfEqualizedPaths, leastExtensionIndex, bestStartIndex, bestEndIndex] = fcn_Path_equalizePathLengths(cellArrayOfUnequalPaths,(figNum));

title(titleString, 'Interpreter','none');

% Check variable types
assert(iscell(cellArrayOfEqualizedPaths));
assert(isnumeric(leastExtensionIndex));
assert(isnumeric(bestStartIndex));
assert(isnumeric(bestEndIndex));

% Check variable sizes
% Show that the cell array has same number of paths after extensions
assert(isequal(size(cellArrayOfEqualizedPaths),[length(cellArrayOfUnequalPaths) 1]));
% Show extensions make the cell array longer
for ith_cell = 1:length(cellArrayOfUnequalPaths)
    assert(length(cellArrayOfEqualizedPaths{ith_cell}(:,1))>=length(cellArrayOfUnequalPaths{ith_cell}(:,1)))
end
assert(isequal(size(leastExtensionIndex),[1 1]));
assert(isequal(size(bestStartIndex),[1 1]));
assert(isequal(size(bestEndIndex),[1 1]));

% % Check variable values
% % assert(isequal(cellArrayOfEqualizedPaths{1},[0 4; cellArrayOfUnequalPaths{1}]));
% % assert(isequal(cellArrayOfEqualizedPaths{2},[cellArrayOfUnequalPaths{2}; 10 2]));
% % assert(isequal(cellArrayOfEqualizedPaths{3},[0 0; cellArrayOfUnequalPaths{3}; 10 0]));
% assert(isequal(leastExtensionIndex,2));
% assert(isequal(bestStartIndex,1));
% assert(isequal(bestEndIndex,2));

% Make sure plot opened up
assert(isequal(get(gcf,'Number'),figNum));

%% BUG case 90101 - a closed loop keeps its closing point
% It was removed as a repeat before the 2026_12_26 fix
square_loop = [0 0; 10 0; 10 10; 0 10; 0 0];
equalized_paths = fcn_Path_equalizePathLengths({square_loop});
assert(isequal(equalized_paths{1}, square_loop));

%% BUG case 90102 - paths that must be shortened do not double back
% Before the 2026_12_26 fix, the new end was added after the old one, which
% it lies behind. These paths go to the right, so X must always increase.
equalized_paths = fcn_Path_equalizePathLengths({[0 0; 10 0],[0 2; 10 2.5]});
for ith_path = 1:2
    assert(all(diff(equalized_paths{ith_path}(:,1))>0));
end
equalized_paths = fcn_Path_equalizePathLengths({[0 0; 9 0; 10 0; 11 0],[0 2; 5 2; 9.5 2.1],[1 4; 5 4; 12 4]});
for ith_path = 1:3
    assert(all(diff(equalized_paths{ith_path}(:,1))>0));
end

%% BUG case 90103 - 3D paths are extended with the slope of their end segment
% These stopped with an error before the 2026_12_27 change. The first path
% must grow from X = 4 to X = 0 at its start, and from X = 8 to X = 12 at its
% end. Its first segment rises 3 in 2 meters, so 4 meters earlier the height
% is 1 - 6 = -5. Its last segment rises 1 in 2 meters, so the end is at 4 + 2.
figNum = 90103;
figure(figNum); clf;
short_path = [4 0 1; 6 0 4; 8 0 5];
long_path  = [0 2 7; 12 2 7];
[equalized_paths, leastExtensionIndex, bestStartIndex, bestEndIndex] = ...
    fcn_Path_equalizePathLengths({short_path; long_path},figNum);
assert(max(abs(equalized_paths{1} - [0 0 -5; short_path; 12 0 7]),[],'all')<1E-10);
assert(isequal(equalized_paths{2}, long_path));
assert(isequal([leastExtensionIndex, bestStartIndex, bestEndIndex],[2 2 2]));

% The XY is that of the same paths in 2D
equalized_2D = fcn_Path_equalizePathLengths({short_path(:,1:2); long_path(:,1:2)},-1);
assert(isequal(equalized_paths{1}(:,1:2), equalized_2D{1}));
assert(isequal(equalized_paths{2}(:,1:2), equalized_2D{2}));

%% BUG case 90104 - 3D paths that are cut get their own height at the cut
% The first path decides where both end. The line through its end, [8 2], at a
% right angle to its last segment, [4 2], goes along [-2 4], so it crosses
% Y = 4 at X = 7. The second path is cut there. It climbs 1 meter per meter
% from X = 4 on, so its height at the cut is 3.
paths_3D = {[0 0 5; 4 0 5; 8 2 5], [0 4 0; 4 4 0; 7.5 4 3.5]};
paths_2D = {paths_3D{1}(:,1:2), paths_3D{2}(:,1:2)};
equalized_paths = fcn_Path_equalizePathLengths(paths_3D,-1);
equalized_2D    = fcn_Path_equalizePathLengths(paths_2D,-1);
for ith_path = 1:2
    assert(isequal(equalized_paths{ith_path}(:,1:2), equalized_2D{ith_path}));
end
assert(isequal(equalized_paths{1}, paths_3D{1}));
assert(max(abs(equalized_paths{2} - [0 4 0; 4 4 0; 7 4 3]),[],'all')<1E-10);

%% BUG case 90105 - 2D and 3D paths together: each keeps its own columns
equalized_paths = fcn_Path_equalizePathLengths({[4 0 1; 8 0 3]; [0 2; 12 2]},-1);
assert(max(abs(equalized_paths{1} - [0 0 -1; 4 0 1; 8 0 3; 12 0 5]),[],'all')<1E-10);
assert(isequal(equalized_paths{2}, [0 2; 12 2]));

%% Functions follow
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   ______                _   _
%  |  ____|              | | (_)
%  | |__ _   _ _ __   ___| |_ _  ___  _ __  ___
%  |  __| | | | '_ \ / __| __| |/ _ \| '_ \/ __|
%  | |  | |_| | | | | (__| |_| | (_) | | | \__ \
%  |_|   \__,_|_| |_|\___|\__|_|\___/|_| |_|___/
%
% See: https://patorjk.com/software/taag/#p=display&f=Big&t=Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%§

%% fcn_INTERNAL_loadData
function cellArrayOfUnequalPaths = fcn_INTERNAL_loadData

% Fill in sample paths (as a starter)
paths_array = fcn_Path_fillSamplePaths;
temp = paths_array';
cellArrayOfUnequalPaths = temp(1:3,:);

end % Ends fcn_INTERNAL_loadData
