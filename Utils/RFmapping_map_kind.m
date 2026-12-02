function mapKind = RFmapping_map_kind(params)
    % Each mapping type owns its source, response table, and derived results.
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
    if ~params.isFineResolution && ...
            (params.isBackgroundMoving || params.isRotation || params.isAllocentricPixelBins)
        mapKind = [mapKind, '_30'];
    end
end
