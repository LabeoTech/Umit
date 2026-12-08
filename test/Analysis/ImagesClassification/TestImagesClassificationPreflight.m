classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestImagesClassificationPreflight < matlab.unittest.TestCase
    %TESTIMAGESCLASSIFICATIONPREFLIGHT The pre-run channel check of ImagesClassification.
    %
    %   ImagesClassification('preflight', SaveFolder, parameters, context)
    %   reads RawFolder/info.txt only and must (1) agree with what the real
    %   import writes, (2) error when a channel the pipeline needs will not
    %   exist, (3) raise the same info.txt-level errors as the import, and
    %   (4) report an unreadable info.txt as a warning, never an error.
    %
    %   Every acquisition is synthetic on a non-square frame (Y ~= X).

    properties (Constant)
        Nx = 6          % raw frame width (X)
        Ny = 4          % raw frame height (Y); not equal to Nx on purpose
        FrameRateHz = 40
    end

    properties
        ProjectRoot char
    end

    properties (TestParameter)
        parityCase = struct( ...
            'threeColors', struct('cam1', {{'Red', 'Green', 'Speckle'}}, 'cam2', {{}}), ...
            'repeatedColor', struct('cam1', {{'Red', 'Green', 'Red'}}, 'cam2', {{}}), ...
            'amberIsYellow', struct('cam1', {{'Amber', 'Green'}}, 'cam2', {{}}), ...
            'fluoWavelengths', struct( ...
                'cam1', {{'Red', 'Fluo #1 475 nm', 'Fluo #2 567 nm'}}, 'cam2', {{}}), ...
            'blankMiddle', struct('cam1', {{'Red', 'blank', 'Green', 'Speckle'}}, 'cam2', {{}}), ...
            'dualCamera', struct('cam1', {{'Red', 'Green'}}, ...
                'cam2', {{'Fluo #1 475 nm', 'Speckle'}}), ...
            'dualWithBlanks', struct('cam1', {{'Red', 'Green', 'blank'}}, ...
                'cam2', {{'Fluo #1 475 nm', 'blank', 'Amber'}}))
    end

    methods (TestClassSetup)
        function resolveProjectRoot(testCase)
            testFolder = fileparts(mfilename('fullpath'));
            testCase.ProjectRoot = extractBefore(testFolder, [filesep 'test']);
        end
    end

    methods (TestMethodSetup)
        function resetCache(testCase)
            clear ImagesClassification
            testCase.addTeardown(@() clear('ImagesClassification'));
        end
    end

    methods (Test)
        function plannedChannelsMatchTheImport(testCase, parityCase)
            spec = struct('cam1', {parityCase.cam1}, 'cam2', {parityCase.cam2}, ...
                'cycles', 6, 'withFrames', true);
            raw = testCase.writeAcquisition(spec);
            saveFolder = testCase.newFolder();
            ImagesClassification(raw, saveFolder, 'ApplyRig', false, 'ArchiveOldData', false);
            written = sort({dir(fullfile(saveFolder, '*.dat')).name});

            % Everything the import wrote is accepted ...
            ImagesClassification('preflight', saveFolder, testCase.parameters(), ...
                testCase.context(raw, written));

            % ... and a file it does not write is refused with exactly the
            % written files listed as produced.
            try
                ImagesClassification('preflight', saveFolder, testCase.parameters(), ...
                    testCase.context(raw, {'zzz.dat'}));
                testCase.verifyFail('Expected ChannelNotProduced.');
            catch exception
                testCase.verifyEqual(exception.identifier, ...
                    'Umitoolbox:ImagesClassification:ChannelNotProduced');
                tokens = regexp(exception.message, 'will produce (.*?), but', 'tokens', 'once');
                testCase.assertNotEmpty(tokens);
                testCase.verifyEqual(sort(strsplit(tokens{1}, ', ')), written);
            end
        end

        function missingChannelNamesTheStepTheChannelAndWhatExists(testCase)
            raw = testCase.writeAcquisition(struct('cam1', {{'Red', 'Green'}}, 'cam2', {{}}));
            expected = testCase.expected({'yellow.dat'}, 'SpeckleMapping_1', 'connection');

            try
                ImagesClassification('preflight', testCase.newFolder(), ...
                    testCase.parameters(), testCase.contextFor(raw, expected));
                testCase.verifyFail('Expected ChannelNotProduced.');
            catch exception
                testCase.verifyEqual(exception.identifier, ...
                    'Umitoolbox:ImagesClassification:ChannelNotProduced');
                testCase.verifySubstring(exception.message, 'yellow.dat');
                testCase.verifySubstring(exception.message, 'step "SpeckleMapping_1"');
                testCase.verifySubstring(exception.message, 'red.dat, green.dat');
            end
        end

        function fileSourceIsNamedAsSuch(testCase)
            raw = testCase.writeAcquisition(struct('cam1', {{'Red'}}, 'cam2', {{}}));
            expected = testCase.expected({'green.dat'}, 'green.dat', 'fileSource');

            testCase.verifyError(@() ImagesClassification('preflight', testCase.newFolder(), ...
                testCase.parameters(), testCase.contextFor(raw, expected)), ...
                'Umitoolbox:ImagesClassification:ChannelNotProduced');
            try
                ImagesClassification('preflight', testCase.newFolder(), ...
                    testCase.parameters(), testCase.contextFor(raw, expected));
            catch exception
                testCase.verifySubstring(exception.message, 'green.dat (file source)');
            end
        end

        function everyMissingChannelIsListedOnce(testCase)
            raw = testCase.writeAcquisition(struct('cam1', {{'Red'}}, 'cam2', {{}}));
            expected = testCase.expected({'green.dat', 'green.dat', 'yellow.dat'}, ...
                'StepX_1', 'connection');
            try
                ImagesClassification('preflight', testCase.newFolder(), ...
                    testCase.parameters(), testCase.contextFor(raw, expected));
                testCase.verifyFail('Expected ChannelNotProduced.');
            catch exception
                testCase.verifyEqual(numel(strfind(exception.message, 'green.dat (step')), 1);
                testCase.verifySubstring(exception.message, 'yellow.dat (step');
            end
        end

        function producedAndNonDatFilesAreAccepted(testCase)
            raw = testCase.writeAcquisition(struct('cam1', {{'Red', 'Green'}}, 'cam2', {{}}));
            expected = testCase.expected({'RED.dat', 'green.dat', 'AcqInfos.mat'}, ...
                'StepX_1', 'connection');

            outcome = ImagesClassification('preflight', testCase.newFolder(), ...
                testCase.parameters(), testCase.contextFor(raw, expected));

            testCase.verifyEmpty(outcome.warnings);
        end

        function aMissingRawFolderIsIgnored(testCase)
            expected = testCase.expected({'yellow.dat'}, 'StepX_1', 'connection');
            for rawFolder = {'Missing', '', '  missing '}
                outcome = ImagesClassification('preflight', testCase.newFolder(), ...
                    testCase.parameters(), testCase.contextFor(rawFolder{1}, expected));
                testCase.verifyEmpty(outcome.warnings);
            end
        end

        function aFolderWithoutInfoTxtIsAWarning(testCase)
            raw = testCase.newFolder();
            outcome = ImagesClassification('preflight', testCase.newFolder(), ...
                testCase.parameters(), testCase.contextFor(raw, ...
                testCase.expected({'yellow.dat'}, 'StepX_1', 'connection')));

            testCase.assertNumElements(outcome.warnings, 1);
            testCase.verifySubstring(outcome.warnings{1}, 'info.txt was not found');
        end

        function anUnreadableInfoTxtIsAWarning(testCase)
            raw = testCase.newFolder();
            fid = fopen(fullfile(raw, 'info.txt'), 'w');
            fclose(fid);    % empty file
            outcome = ImagesClassification('preflight', testCase.newFolder(), ...
                testCase.parameters(), testCase.contextFor(raw, ...
                testCase.expected({'yellow.dat'}, 'StepX_1', 'connection')));

            testCase.assertNumElements(outcome.warnings, 1);
            testCase.verifySubstring(outcome.warnings{1}, 'could not be read');
        end

        function importLevelErrorsAreRaisedBeforeTheRun(testCase)
            noExpected = testCase.expected({}, '', 'connection');

            allBlank = testCase.writeAcquisition(struct('cam1', {{'blank', 'blank'}}, 'cam2', {{}}));
            testCase.verifyError(@() testCase.preflight(allBlank, noExpected), ...
                'Umitoolbox:ImagesClassification:NoImagedIllumination');

            inconsistent = testCase.writeAcquisition(struct( ...
                'cam1', {{'Red', 'Green', 'Red'}}, 'cam2', {{}}, 'exposures', [3 3 5]));
            testCase.verifyError(@() testCase.preflight(inconsistent, noExpected), ...
                'Umitoolbox:ImagesClassification:InconsistentRepeatedExposure');

            incomplete = testCase.writeAcquisition(struct( ...
                'cam1', {{'Red', 'Green', 'Speckle'}}, 'cam2', {{}}, 'noExposureSlots', 2));
            testCase.verifyError(@() testCase.preflight(incomplete, noExpected), ...
                'Umitoolbox:ImagesClassification:IncompleteSlotExposure');

            acrossCameras = testCase.writeAcquisition(struct( ...
                'cam1', {{'Red', 'Green'}}, 'cam2', {{'Red', 'Speckle'}}));
            testCase.verifyError(@() testCase.preflight(acrossCameras, noExpected), ...
                'Umitoolbox:ImagesClassification:RepeatedChannelAcrossCameras');
        end

        function theImportRaisesTheSameErrors(testCase)
            % The refactored import and the preflight share the rules.
            raw = testCase.writeAcquisition(struct( ...
                'cam1', {{'Red', 'Green'}}, 'cam2', {{'Red', 'Speckle'}}, ...
                'cycles', 3, 'withFrames', true));
            testCase.verifyError(@() ImagesClassification(raw, testCase.newFolder(), ...
                'ApplyRig', false, 'ArchiveOldData', false), ...
                'Umitoolbox:ImagesClassification:RepeatedChannelAcrossCameras');
        end

        function unevenRepeatedChannelIsAWarning(testCase)
            noExpected = testCase.expected({}, '', 'connection');

            uneven = testCase.writeAcquisition(struct('cam1', {{'Red', 'Red', 'Green'}}, 'cam2', {{}}));
            outcome = testCase.preflight(uneven, noExpected);
            testCase.assertNumElements(outcome.warnings, 1);
            testCase.verifySubstring(outcome.warnings{1}, 'Repeated illumination channel "red"');
            testCase.verifySubstring(outcome.warnings{1}, 'not evenly spaced');

            even = testCase.writeAcquisition(struct( ...
                'cam1', {{'Red', 'Green', 'Red', 'Green'}}, 'cam2', {{}}));
            testCase.verifyEmpty(testCase.preflight(even, noExpected).warnings);
        end

        function theResultIsCachedUntilInfoTxtChanges(testCase)
            spyFolder = testCase.newFolder();
            fid = fopen(fullfile(spyFolder, 'ReadInfoFile.m'), 'w');
            fprintf(fid, ['function out = ReadInfoFile(FolderPath)\n' ...
                'spy = getappdata(0, ''imagesClassificationSpy'');\n' ...
                'spy.count = spy.count + 1;\n' ...
                'setappdata(0, ''imagesClassificationSpy'', spy);\n' ...
                'out = spy.real(FolderPath);\nend\n']);
            fclose(fid);
            setappdata(0, 'imagesClassificationSpy', struct('count', 0, 'real', @ReadInfoFile));
            testCase.addTeardown(@() rmappdata(0, 'imagesClassificationSpy'));
            warningState = warning('off', 'MATLAB:dispatcher:nameConflict');
            testCase.addTeardown(@() warning(warningState));
            addpath(spyFolder, '-begin');
            testCase.addTeardown(@() iRemoveSpy(spyFolder));
            clear ImagesClassification

            raw = testCase.writeAcquisition(struct('cam1', {{'Red', 'Green'}}, 'cam2', {{}}));
            expected = testCase.expected({'yellow.dat'}, 'StepX_1', 'connection');
            for k = 1:3
                testCase.verifyError(@() testCase.preflight(raw, expected), ...
                    'Umitoolbox:ImagesClassification:ChannelNotProduced');
            end
            spy = getappdata(0, 'imagesClassificationSpy');
            testCase.verifyEqual(spy.count, 1, 'info.txt is read once while it is unchanged.');

            % A different size (one more slot) invalidates the entry.
            testCase.writeInfo(raw, struct('cam1', {{'Red', 'Green', 'Amber'}}, 'cam2', {{}}));
            testCase.verifyEmpty(testCase.preflight(raw, expected).warnings);
            spy = getappdata(0, 'imagesClassificationSpy');
            testCase.verifyEqual(spy.count, 2);
        end

        function invalidCallsAreRefused(testCase)
            raw = testCase.writeAcquisition(struct('cam1', {{'Red'}}, 'cam2', {{}}));
            testCase.verifyError(@() ImagesClassification('preflight', testCase.newFolder(), ...
                testCase.parameters()), 'Umitoolbox:ImagesClassification:InvalidPreflightCall');
            testCase.verifyError(@() ImagesClassification('preflight', testCase.newFolder(), ...
                testCase.parameters(), struct('NoRawFolder', raw)), ...
                'Umitoolbox:ImagesClassification:InvalidPreflightContext');
        end

        function pipelineInfoDeclaresThePreflight(testCase)
            info = ImagesClassification('pipelineInfo');
            testCase.verifyTrue(info.supportsPreflight);
            testCase.verifyEqual(info.freshSaveFolderRole, 'acquisition-initializer');
        end

        function preflightLeavesTheSaveFolderUntouched(testCase)
            raw = testCase.writeAcquisition(struct('cam1', {{'Red', 'Green'}}, 'cam2', {{}}));
            saveFolder = testCase.newFolder();
            testCase.preflight(raw, testCase.expected({'red.dat'}, 'StepX_1', 'connection'), ...
                saveFolder);
            testCase.verifyEmpty(setdiff({dir(saveFolder).name}, {'.', '..'}));
        end

        function pipelineManagerReportsTheChannelPerFolder(testCase)
            % End to end: the real ImagesClassification through
            % PipelineManager.validateNodePreflight.
            parserFolder = iCreateFixtureCategory(testCase.ProjectRoot);
            testCase.addTeardown(@() iRemoveFixtureCategory(parserFolder, testCase.ProjectRoot));

            rawRG = testCase.writeAcquisition(struct('cam1', {{'Red', 'Green'}}, 'cam2', {{}}));
            rawRGA = testCase.writeAcquisition(struct('cam1', {{'Red', 'Green', 'Amber'}}, 'cam2', {{}}));
            saveRG = testCase.newFolder();
            saveRGA = testCase.newFolder();

            pm = PipelineManager({saveRG, saveRGA}, {rawRG, rawRGA}, testCase.ProjectRoot);
            pm.addStep('ImagesClassification');
            pm.addStep('pmSkipStepA', 'input', 'ImagesClassification_1:yellow.dat');

            [tf, report] = pm.validateNodePreflight('throwOnError', false);

            testCase.verifyFalse(tf);
            testCase.assertNumElements(report.folderErrors, 1);
            testCase.verifyEqual(report.folderErrors.saveFolder, pm.SaveFolderList{1});
            testCase.verifySubstring(report.folderErrors.message, 'yellow.dat');
            testCase.verifySubstring(report.folderErrors.message, 'pmSkipStepA_1');
            testCase.verifySubstring(report.folderErrors.message, 'red.dat, green.dat');
        end
    end

    methods (Test)
        function addStepOffersOnlyTheProducedChannels(testCase)
            % PipelineManager.getStepOutputFileAvailability feeds the Add-step
            % choices: only what the acquisitions of the chosen folders produce.
            parserFolder = iCreateFixtureCategory(testCase.ProjectRoot);
            testCase.addTeardown(@() iRemoveFixtureCategory(parserFolder, testCase.ProjectRoot));
            rawRG = testCase.writeAcquisition(struct('cam1', {{'Red', 'Green'}}, 'cam2', {{}}));
            rawRGA = testCase.writeAcquisition(struct('cam1', {{'Red', 'Green', 'Amber'}}, 'cam2', {{}}));
            pm = PipelineManager({testCase.newFolder(), testCase.newFolder()}, ...
                {rawRG, rawRGA}, testCase.ProjectRoot);
            pm.addStep('ImagesClassification');

            availability = pm.getStepOutputFileAvailability(pm.nodes(1).id);

            testCase.verifyTrue(availability.known);
            testCase.verifyEqual(availability.files, ...
                {'red.dat', 'green.dat', 'AcqInfos.mat', 'yellow.dat'});
            testCase.verifyEqual(availability.nFoldersByFile, [2 2 2 1]);
            testCase.verifyEqual(availability.nFolders, 2);

            % An unreadable acquisition gives no answer: nothing is filtered.
            pmMissing = PipelineManager({testCase.newFolder()}, {testCase.newFolder()}, ...
                testCase.ProjectRoot);
            pmMissing.addStep('ImagesClassification');
            testCase.verifyFalse(pmMissing.getStepOutputFileAvailability(pmMissing.nodes(1).id).known);
        end
    end

    methods (Access = private)
        function folder = newFolder(testCase)
            folder = testCase.applyFixture( ...
                matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
        end

        function parameters = parameters(~)
            parameters = struct('name', {'BinningTemp'}, 'value', {1}, 'default', {1});
        end

        function expected = expected(~, files, consumer, kind)
            expected = struct('file', {}, 'consumer', {}, 'kind', {});
            for k = 1:numel(files)
                expected(end + 1) = struct('file', files{k}, ...
                    'consumer', consumer, 'kind', kind); %#ok<AGROW>
            end
        end

        function context = context(~, rawFolder, files)
            %CONTEXT Context expecting the given files (a cellstr) as connections.
            expected = struct('file', {}, 'consumer', {}, 'kind', {});
            for k = 1:numel(files)
                expected(end + 1) = struct('file', files{k}, ...
                    'consumer', 'StepX_1', 'kind', 'connection'); %#ok<AGROW>
            end
            context = struct('RawFolder', rawFolder, 'NodeID', 1, ...
                'StepName', 'ImagesClassification_1', 'ExpectedFiles', expected);
        end

        function context = contextFor(~, rawFolder, expected)
            context = struct('RawFolder', rawFolder, 'NodeID', 1, ...
                'StepName', 'ImagesClassification_1', 'ExpectedFiles', expected);
        end

        function outcome = preflight(testCase, raw, expected, saveFolder)
            if nargin < 4
                saveFolder = testCase.newFolder();
            end
            outcome = ImagesClassification('preflight', saveFolder, ...
                testCase.parameters(), testCase.contextFor(raw, expected));
        end

        function raw = writeAcquisition(testCase, spec)
            %WRITEACQUISITION Write a synthetic raw folder: info.txt, and the
            %   img files when spec.withFrames is true.
            raw = testCase.newFolder();
            testCase.writeInfo(raw, spec);
            if ~isfield(spec, 'withFrames') || ~spec.withFrames
                return
            end
            cams = {spec.cam1, spec.cam2};
            fileNames = {'img_00000.bin', 'imgCam2_00000.bin'};
            [xx, yy] = meshgrid(1:testCase.Nx, 1:testCase.Ny);
            pattern = uint16((yy - 1) * testCase.Nx + xx - 1);
            for cam = 1:numel(cams)
                slots = cams{cam};
                if isempty(slots), continue, end
                nSaved = sum(~strcmpi(strtrim(slots), 'blank'));
                fid = fopen(fullfile(raw, fileNames{cam}), 'w');
                testCase.assertNotEqual(fid, -1);
                fwrite(fid, int32([0 testCase.Nx testCase.Ny 0 0]), 'int32');
                for k = 1:spec.cycles * nSaved
                    image = uint16(1000 * (mod(k - 1, nSaved) + 1) + k) + pattern;
                    fwrite(fid, uint64([k; 0; k]), 'uint64');
                    fwrite(fid, image.', 'uint16');    % x-fastest
                end
                fclose(fid);
            end
        end

        function writeInfo(testCase, raw, spec)
            %WRITEINFO Write info.txt. Optional spec.exposures (per slot, ms)
            %   and spec.noExposureSlots (slot numbers without an ExposureN line).
            cams = {spec.cam1, spec.cam2};
            isDual = ~isempty(spec.cam2);
            lines = {'Scan info', 'Camera Model: CS2100M', ...
                sprintf('FrameRateHz:%.10g', testCase.FrameRateHz), ...
                sprintf('Width: %d', testCase.Nx), sprintf('Height: %d', testCase.Ny), ...
                'Binning: 1', 'ExposureMsec: 3', 'ExposureFluoMsec: 3', ...
                'ExposureSpeckleMsec: 3'};
            n = 0;
            for cam = 1:numel(cams)
                for s = 1:numel(cams{cam})
                    n = n + 1;
                    lines{end + 1} = sprintf('Illumination%d: %s', n, cams{cam}{s}); %#ok<AGROW>
                    exposure = 3;
                    if isfield(spec, 'exposures')
                        exposure = spec.exposures(n);
                    end
                    if ~isfield(spec, 'noExposureSlots') || ~ismember(n, spec.noExposureSlots)
                        lines{end + 1} = sprintf('Exposure%d: %g', n, exposure); %#ok<AGROW>
                    end
                    if isDual
                        lines{end + 1} = sprintf('Illumination%dCameraIdx: %d', n, cam); %#ok<AGROW>
                        lines{end + 1} = sprintf('Illumination%dFrameIdx: %d', n, s - 1); %#ok<AGROW>
                    end
                end
            end
            fid = fopen(fullfile(raw, 'info.txt'), 'w');
            testCase.assertNotEqual(fid, -1);
            fprintf(fid, '%s\n', lines{:});
            fclose(fid);
        end
    end
end

function iRemoveSpy(spyFolder)
if any(strcmp(strsplit(path, pathsep), spyFolder))
    rmpath(spyFolder);
end
clear ImagesClassification ReadInfoFile
end

function parserFolder = iCreateFixtureCategory(projectRoot)
% PipelineManager discovers functions under Analysis/: copy the consumer fixture
% into a temporary category there (createAnalysisFixtureCategory).
fixtureFile = fullfile(projectRoot, 'test', 'PipelineManager', 'fixtures', 'pmSkipStepA.m');
parserFolder = createAnalysisFixtureCategory(projectRoot, ...
    struct('name', 'pmSkipStepA', 'source', fixtureFile));
end

function iRemoveFixtureCategory(parserFolder, projectRoot)
analysisFolder = fullfile(projectRoot, 'Analysis');
if ~startsWith(parserFolder, [analysisFolder filesep], 'IgnoreCase', true)
    error('Umitoolbox:TestImagesClassificationPreflight:UnsafeCleanupPath', ...
        'Refusing to remove a folder outside Analysis.');
end
clear pmSkipStepA
if any(strcmp(strsplit(path, pathsep), parserFolder))
    rmpath(parserFolder);
end
if isfolder(parserFolder)
    rmdir(parserFolder, 's');
end
end
