function [mapKind, rotationBinCount] = RFmapping_map_kind(params)
    % Each mapping type owns its source, response table, and derived results.
    rotationBinCount = 30;
    if params.isVerticalBar
        mapKind = sprintf('bar_%gdeg', params.barBinWidthDeg);
    elseif params.isBackgroundMoving
        mapKind = 'egocentric';
    elseif params.isRotation
        mapKind = 'rotation';
    elseif params.isAllocentricPixelBins
        mapKind = 'allocentric_pixelbins';
    else
        mapKind = 'regular';
    end
    if ~params.isFineResolution && params.isRotation
        if isfield(params, 'rotationBinCount')
            rotationBinCount = params.rotationBinCount;
        end
        assert(isscalar(rotationBinCount) && ismember(rotationBinCount, [30 120]), ...
            'Coarse rotate maps support 30 or 120 azimuth bins.');
        mapKind = sprintf('rotation_%d', rotationBinCount);
    elseif ~params.isFineResolution && (params.isBackgroundMoving || params.isAllocentricPixelBins)
        mapKind = [mapKind, '_30'];
    end
end
