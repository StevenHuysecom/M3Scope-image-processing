%% Function JD_rel
%Calculate the relative Jumping distance between sets of localizations

%Input parameters:
%inputarr: full frame-x-y array of whole data
%framedist: distance in frames to be calculated (should be integer)
%maxdist: maximum distance than linking should be reported - same units as
%inputarr
%verbosemin: 1 if verbose is wanted, 0 otherwise.
%varargin:
%   If wanted, a named argument "AlternativeLookupPosList", and its
%   contents. If this is supplied, it will use this lookuplist as lookup.
%   If not supplied (or a 0 is supplied), it will use inputarr as
%   lookuplist as well.

%Output parameters:
%totfinalarr: 1D array of all relative jumping distances

%Required scripts: calculaterelativepos
function totfinalarr = JD_Rel(inputarr,framedist,maxdist,verbosemin,varargin)
    %Add inputParser for an alternative lookup pos list - i.e. if you want
    %a different set of localizations as 'start' and 'end' poslist.
    %Normally this is not the case (i.e. AlternativeLookupPostList = 0),
    %and then it uses inputarr for both start and end.
    %Alternatively, supply an AlternativeLookupPosList as Nx4 array
    p = inputParser;
    %Default parameter(s)
    addParameter(p, 'AlternativeLookupPosList', 0);
    % Parse the input arguments
    parse(p, varargin{:});
    %Get the AlternativeLookupPosList
    AlternativeLookupPosList = p.Results.AlternativeLookupPosList;
    
    %Normal behaviour - no alternative lookup pos list
    if size(AlternativeLookupPosList,1) == 1 && AlternativeLookupPosList == 0
        %Get frame list for further processing
        framelist = accumarray(inputarr(:,1),1);
        %SPEED: pre-compute the running start index of every frame once,
        %instead of re-summing framelist(1:fr-1) inside the loop (that made
        %the loop scale with the SQUARE of the number of frames).
        frameStart = [1; cumsum(framelist(:))+1];
        % Now we have a list of localisations belonging to tracks, ordered by frame
        %lets do some relative distance calculation
        startfr = 1;
        endfr = max(inputarr(:,1))-framedist;
        totsize = 0;
        verbose = verbosemin;
    
        %Remove 0-values only if we're comparing same frame
        if framedist == 0
            removediagonal = 1;
        else
            removediagonal = 0;
        end
        finalarrcell = cell(endfr,1); %SPEED: pre-allocate instead of growing
        for fr = startfr:endfr
            startid = frameStart(fr);
            frame1list = inputarr(startid:startid+framelist(fr)-1,:);
            startid = frameStart(fr+framedist);
            frame2list = inputarr(startid:startid+framelist(fr+framedist)-1,:);
            finalarrcell{fr} = TARDISanalysis.calculaterelativepos(frame1list,frame2list,maxdist,verbose,removediagonal);
            totsize = totsize+size(finalarrcell{fr},1);
            if (mod(fr,100) == 0) && (verbosemin)
                disp(['Frame ' num2str(fr) ' of ' num2str(endfr)])
            end
        end
        totfinalarr = zeros(totsize,1);
        curpos = 1;
        for fr = startfr:endfr
            if ~isempty(finalarrcell{fr})
                totfinalarr(curpos:curpos+size(finalarrcell{fr},1)-1) = finalarrcell{fr};
                curpos = curpos+size(finalarrcell{fr},1);
            end
        end
    % Different start and end lookup arrays - i.e. Alternative Lookup Pos
    % List has some data
    else
        %Get frame list for further processing
        framelist_start = accumarray(inputarr(:,1),1);
        framelist_lookup = accumarray(AlternativeLookupPosList(:,1),1);
        %SPEED: see comment above - running start indices, computed once
        frameStart_start = [1; cumsum(framelist_start(:))+1];
        frameStart_lookup = [1; cumsum(framelist_lookup(:))+1];
        % Now we have a list of localisations belonging to tracks, ordered by frame
        %lets do some relative distance calculation
        startfr = 1;
        endfr = min(max(inputarr(:,1)),max(AlternativeLookupPosList(:,1)))-framedist;
        totsize = 0;
        verbose = verbosemin;
    
        %Remove 0-values only if we're comparing same frame
        if framedist == 0
            removediagonal = 1;
        else
            removediagonal = 0;
        end
        finalarrcell = cell(endfr,1); %SPEED: pre-allocate instead of growing
        for fr = startfr:endfr
            %Ensure that frame1list is from the 'start' framelist...
            startid = frameStart_start(fr);
            frame1list = inputarr(startid:startid+framelist_start(fr)-1,:);
            %And that frame2list is from the 'lookup' framelist
            startid = frameStart_lookup(fr+framedist);
            frame2list = AlternativeLookupPosList(startid:startid+framelist_lookup(fr+framedist)-1,:);
            %Calculating final relative positions is the same operation
            finalarrcell{fr} = TARDISanalysis.calculaterelativepos(frame1list,frame2list,maxdist,verbose,removediagonal);
            totsize = totsize+size(finalarrcell{fr},1);
            if (mod(fr,100) == 0) && (verbosemin)
                disp(['Frame ' num2str(fr) ' of ' num2str(endfr)])
            end
        end
        totfinalarr = zeros(totsize,1);
        curpos = 1;
        for fr = startfr:endfr
            if ~isempty(finalarrcell{fr})
                totfinalarr(curpos:curpos+size(finalarrcell{fr},1)-1) = finalarrcell{fr};
                curpos = curpos+size(finalarrcell{fr},1);
            end
        end
    end
end

