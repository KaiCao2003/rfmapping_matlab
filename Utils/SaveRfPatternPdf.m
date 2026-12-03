function SaveRfPatternPdf(saveDir, xCenterDeg, yCenterDeg, screenWidthPix, ...
        screenHeightPix, screenDeg, singletonSizeDeg, fullHeightBar, lumName, params)
    % response.csv already contains the exact displayed counts or rates per unit.
    pythonExecutable = '/home/kai/.virtualenvs/rfmapping/bin/python';
    if isfield(params, 'rfPythonExecutable')
        pythonExecutable = params.rfPythonExecutable;
    end
    renderer = fullfile(fileparts(mfilename('fullpath')), 'RFmapping_render_pdfs.py');
    parts = {pythonExecutable, '-B', renderer, fullfile(saveDir, 'response.csv'), ...
        fullfile(saveDir, 'pdf'), ['--x-deg=' joinDegrees(xCenterDeg)], ...
        ['--y-deg=' joinDegrees(yCenterDeg)], '--screen-width-px', num2str(screenWidthPix), ...
        '--screen-height-px', num2str(screenHeightPix), '--screen-deg', num2str(screenDeg), ...
        '--singleton-size-deg', num2str(singletonSizeDeg), '--lum', lumName};
    if fullHeightBar
        parts{end+1} = '--full-height';
    end
    parts = cellfun(@shellQuote, parts, 'UniformOutput', false);
    status = system(strjoin(parts, ' '), '-echo');
    assert(status == 0, 'RFmapping:PdfExportFailed', 'PDF rendering failed for %s.', saveDir);
end

function text = joinDegrees(values)
    text = char(strjoin(compose('%.17g', values(:)), ','));
end

function value = shellQuote(value)
    q = char(39);
    value = [q strrep(char(value), q, [q '"' q '"' q]) q];
end
