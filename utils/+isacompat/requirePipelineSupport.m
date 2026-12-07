% -------------------------------------------------------------------------
% Instance Space Analysis (ISA) Toolkit
% Copyright (c) 2026 Mario Andres Munoz Acosta and contributors
% School of Computing and Information Systems
% The University of Melbourne, Australia
%
% SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
% License: https://polyformproject.org/licenses/noncommercial/1.0.0/
%
% You may use, modify, and redistribute this software for non-commercial
% research and educational purposes only. Commercial use requires prior
% written permission. See the LICENSE file for full terms.
%
% Reference:
%   Smith-Miles, K. & Munoz, M.A. (2023). Instance Space Analysis for
%   Algorithm Testing. ACM Computing Surveys, 55(12), Article 255.
%   https://doi.org/10.1145/3572895
% -------------------------------------------------------------------------
function requirePipelineSupport(opts,stages)
if ~isacompat.isOctave(), return; end
if compare_versions(version,'11.1.0','<')
    error('ISA:compat:runtimeVersion','The serial pipeline requires Octave >=11.1 and the tested packages.');
end
if isempty(which('readtable')) || isempty(which('fitcknn'))
    error('ISA:compat:missingPackages','Load Datatypes 1.6.3 and Statistics 2.0.0 before building.');
end
% Datatypes before 1.6.3 drops an empty numeric field in a CSV instead of
% reading it as NaN, so INIT would stop on a table-size error rather than
% treat the cell as a missing value (#73).
datatypes = pkg('list','datatypes');
if ~isempty(datatypes) && compare_versions(datatypes{1}.version,'1.6.3','<')
    error('ISA:compat:packageVersion', ...
        'Datatypes %s reads an empty CSV cell incorrectly; load Datatypes 1.6.3 or later.', ...
        datatypes{1}.version);
end
if opts.general.parallel, isacompat.requireFeature('parallel'); end
if any(strcmp(stages,'pythia')), isacompat.requirePythiaSupport(opts.pythia); end
if any(strcmp(stages,'trace')) && strcmpi(opts.trace.method,'legacy')
    error('ISA:compat:unsupportedFeature','Octave supports trace.method=trace3. Legacy polygon operations are MATLAB-only.');
end
isacompat.requireOutputSupport(opts);
end
