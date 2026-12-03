classdef SkillScriptsTest < matlab.unittest.TestCase
% SkillScriptsTest  The skill scripts in .claude/skills/ against the toolkit.
%   evaluate (feature-proposal) and threshold_sweep (performance-thresholds)
%   predict what INIT and PRELIM will do with a metadata file, and verify
%   (feature-recovery) decides when a definition reproduces a column. These
%   cases keep those predictions tied to the toolkit, so a change to INIT's
%   missing-value rule or to PRELIM's labelling fails here rather than leaving
%   the scripts quietly out of date.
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

    properties
        Folder
        Ids
        Src
        E
        Y
        C1
    end

    methods (TestMethodSetup)
        function setup(tc)
            root = testRepoRoot();
            skills = fullfile(root, '.claude', 'skills');
            addpath(root, [root 'core'], [root 'utils'], [root 'output'], ...
                fullfile(skills, 'feature-proposal', 'scripts'), ...
                fullfile(skills, 'performance-thresholds', 'scripts'), ...
                fullfile(skills, 'feature-recovery', 'scripts'));
            fixture = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            tc.Folder = fixture.Folder;
            tc.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture( ...
                {'ISA:INIT:incompleteInstances', 'threshold_sweep:incompleteOutcomes', ...
                 'threshold_sweep:invalidPerformance'}));
            rng(3);
            n = 60;
            tc.Ids = cellstr("i" + (1:n)');
            tc.Src = repmat({'genA'; 'genB'; 'genC'}, n/3, 1);
            tc.E = rand(n, 3);
            tc.Y = [tc.E(:,1) + 0.1*rand(n,1), 1 - tc.E(:,2) + 0.1*rand(n,1)];
            tc.C1 = tc.E(:,1).^2 + 0.05*rand(n,1);
        end
    end

    methods (Test)
        function testEvaluateRemovesWhatInitRemoves(tc)
            % One gap in a candidate and one missing outcome: within the limit.
            C = [tc.C1, rand(numel(tc.Ids), 1)];
            C(5, 2) = NaN;
            Yg = tc.Y; Yg(7, 1) = NaN;
            r = tc.evaluateOn(C, Yg);
            tc.verifyFalse(r.overLimit);
            data = INIT([tc.writeMetadata([tc.E C], Yg) filesep], ISAdefaults(struct()));
            tc.verifyEqual(sort(r.removed(:)), sort(setdiff(tc.Ids, data.instlabels)));
        end

        function testEvaluateLimitCountsCandidatesTogether(tc)
            % Each candidate is under 5%, but with a missing outcome 5 of 60
            % instances have a gap: INIT stops, and evaluate must say so.
            C = [tc.C1, rand(numel(tc.Ids), 2)];
            C([5 12], 2) = NaN;
            C([20 33], 3) = NaN;
            Yg = tc.Y; Yg(7, 1) = NaN;
            r = tc.evaluateOn(C, Yg);
            tc.verifyTrue(r.overLimit);
            tc.verifyNumElements(r.removed, 5);
            folder = tc.writeMetadata([tc.E C], Yg);
            tc.verifyError(@() INIT([folder filesep], ISAdefaults(struct())), 'ISA:INIT:incompleteData');
        end

        function testEvaluateSurvivesEmptyCandidate(tc)
            % A wholly missing or infinite candidate fails on its own and
            % must not abort the evaluation of the others.
            for bad = [NaN Inf]
                C = [tc.C1, rand(numel(tc.Ids), 1), repmat(bad, numel(tc.Ids), 1)];
                r = tc.evaluateOn(C, tc.Y);
                tc.verifyEqual(r.degeneracy.alive(:)', [true true false]);
            end
        end

        function testSweepLabelsMatchPrelim(tc)
            % The labels must be PRELIM's on the instances INIT keeps. Row 7
            % misses an outcome and row 9 a feature value; both go.
            Yg = tc.Y; Yg(7, 1) = NaN;
            X = tc.E; X(9, 2) = NaN;
            file = fullfile(tc.writeMetadata(X, Yg), 'metadata.csv');
            r = threshold_sweep(file, 'Print', false);
            keep = true(numel(tc.Ids), 1); keep([7 9]) = false;
            tc.verifyEqual(r.data.nIncomplete, 2);
            tc.verifyEqual(r.data.nMissingOutcome, 1);
            popts = struct('MaxPerf', false, 'AbsPerf', false, 'betaThreshold', 0.55, ...
                'auto', false, 'bound', false, 'norm', false);
            for k = 1:numel(r.labels)
                popts.epsilon = r.sweep.epsilon(k);
                [~, ~, out] = PRELIM(zeros(sum(keep), 1), Yg(keep, :), popts);
                tc.verifyEqual(r.labels{k}, out.Ybin, sprintf('rung %d', k));
            end
        end

        function testSweepIgnoresNegativeInRemovedRow(tc)
            % INIT removes row 4 for its gap before PRELIM checks for
            % negatives, so the build runs and the sweep must label it.
            Yg = tc.Y; Yg(4, :) = [NaN -1];
            file = fullfile(tc.writeMetadata(tc.E, Yg), 'metadata.csv');
            r = threshold_sweep(file, 'Print', false);
            tc.verifyEqual(r.data.nInvalid, 0);
            tc.verifyNotEmpty(r.labels);
            % An infinite value stops INIT wherever it is.
            Yi = tc.Y; Yi(4, 2) = Inf;
            file = fullfile(tc.writeMetadata(tc.E, Yi), 'metadata.csv');
            r = threshold_sweep(file, 'Print', false);
            tc.verifyGreaterThan(r.data.nInvalid, 0);
            tc.verifyEmpty(r.labels);
        end

        function testVerifyKeepsTrimmedCellPrecision(tc)
            % A writer that trims trailing zeros prints 0.00 as 0. A wrong
            % 0.49 against that cell must not pass as EXACT, while a column at
            % fixed significant figures still matches at its own precision.
            fid = fopen(fullfile(tc.Folder, 'feats.csv'), 'w');
            fprintf(fid, ['Instances,feature_trim,feature_sig\n' ...
                'a,0,12345.6\nb,0.2,0.123456\nc,0.4,3.14159\nd,0.6,271.828\n']);
            fclose(fid);
            tc.writeDefs('defs_wrong', '[0.49 0.2 0.4 0.6]');
            tc.writeDefs('defs_right', '[0.004 0.2 0.4 0.6]');
            r = verify(fullfile(tc.Folder, 'feats.csv'), fullfile(tc.Folder, 'defs_wrong.m'), 'Print', false);
            tc.verifyEqual({r.columns.verdict}, {'PARTIAL', 'EXACT'});
            r = verify(fullfile(tc.Folder, 'feats.csv'), fullfile(tc.Folder, 'defs_right.m'), 'Print', false);
            tc.verifyEqual({r.columns.verdict}, {'EXACT', 'EXACT'});
        end
    end

    methods
        function r = evaluateOn(tc, C, Yg)
            names = arrayfun(@(j) sprintf('feature_c%d', j), 1:size(C, 2), 'UniformOutput', false);
            writetable(cell2table([tc.Ids num2cell(tc.E) tc.Src], 'VariableNames', ...
                {'Instances', 'feature_e1', 'feature_e2', 'feature_e3', 'source'}), ...
                fullfile(tc.Folder, 'existing.csv'));
            writetable(cell2table([tc.Ids num2cell(C)], 'VariableNames', ['Instances', names]), ...
                fullfile(tc.Folder, 'cand.csv'));
            writetable(cell2table([tc.Ids num2cell(Yg)], 'VariableNames', {'Instances', 'algo_a', 'algo_b'}), ...
                fullfile(tc.Folder, 'perf.csv'));
            r = evaluate(fullfile(tc.Folder, 'cand.csv'), fullfile(tc.Folder, 'perf.csv'), ...
                'Existing', fullfile(tc.Folder, 'existing.csv'), 'Print', false);
        end

        function folder = writeMetadata(tc, X, Yg)
            % A metadata.csv for INIT, in its own folder, with NaN written out.
            folder = fullfile(tc.Folder, sprintf('meta%d', randi(1e9)));
            mkdir(folder);
            names = arrayfun(@(j) sprintf('feature_x%d', j), 1:size(X, 2), 'UniformOutput', false);
            T = cell2table([tc.Ids num2cell(X) tc.Src num2cell(Yg)], 'VariableNames', ...
                ['Instances', names, 'source', 'algo_a', 'algo_b']);
            writetable(T, fullfile(folder, 'metadata.csv'));
        end

        function writeDefs(tc, name, trimValues)
            fid = fopen(fullfile(tc.Folder, [name '.m']), 'w');
            fprintf(fid, ['function d = %s()\n' ...
                'd.load = @(p) containers.Map({''a'',''b'',''c'',''d''}, {1, 2, 3, 4});\n' ...
                'tv = %s; sv = [12345.64 0.1234561 3.141592 271.8282];\n' ...
                'd.features = {''feature_trim'', @(i) tv(i); ''feature_sig'', @(i) sv(i)};\n' ...
                'end\n'], name, trimValues);
            fclose(fid);
        end
    end
end
