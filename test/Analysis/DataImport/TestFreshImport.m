classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestFreshImport < matlab.unittest.TestCase
    %TESTFRESHIMPORT Fresh import of a SaveFolder (project redesign Phase 4).
    %
    %   planFreshImport (deletion scope, brief section 4 Q2), applyFreshImport
    %   (backup, ledger events, deletion) and prepareFreshImport (consent,
    %   refusal before anything is touched). The importer integration is in
    %   TestRunImagesClassification / TestImportFromTif.

    properties
        Folder = ''
    end

    methods (TestMethodSetup)
        function createFolder(testCase)
            addpath(genpath(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))))));
            testCase.Folder = tempname;
            mkdir(testCase.Folder);
        end
    end

    methods (TestMethodTeardown)
        function removeFolder(testCase)
            if isfolder(testCase.Folder)
                rmdir(testCase.Folder, 's');
            end
        end
    end

    methods (Test)
        function testPlanListsKnownArtefactsAndKeepsTheRest(testCase)
            testCase.populateImportedFolder();

            plan = planFreshImport(testCase.Folder);

            testCase.verifyTrue(plan.hasPreviousImport);
            testCase.verifyEqual(sort(plan.toDelete), sort(testCase.derivedNames()));
            testCase.verifyEqual(sort(plan.keptRaw), sort({'img_0001.bin', 'info.txt', ...
                'Comments.txt', 'Snapshot_1.png', 'input_0001.tif'}));
            testCase.verifyEqual(sort(plan.keptLedgers), sort({'UMITRigLedger.json'}));
            testCase.verifyEqual(plan.keptBackups, {'bkp_20260101_000000.zip'});
            testCase.verifyEqual(sort(plan.unknown), sort({'my_notes.docx', ['userStuff' filesep]}));
            testCase.verifyTrue(plan.rigLedgerExists);
            testCase.verifyFalse(plan.projectLedgerBound);
            % Planning never writes.
            testCase.verifyEqual(sort(testCase.entries()), sort(testCase.allNames()));
        end

        function testQuarantinedRigLedgersAreKeptNotDeletedNorUnknown(testCase)
            % UMITRigLedger.quarantineInvalidLedger leaves
            % UMITRigLedger.invalid_<timestamp>.json in the folder: it is a ledger
            % (kept), not an unknown item, and a fresh import never deletes it.
            testCase.populateImportedFolder();
            names = {'UMITRigLedger.invalid_20261020T101500.json', ...
                'UMITRigLedger.invalid_20261020T101500_2.json'};
            for k = 1:numel(names)
                testCase.writeFile(names{k});
            end

            plan = planFreshImport(testCase.Folder);

            testCase.verifyEqual(sort(plan.keptLedgers), sort([{'UMITRigLedger.json'}, names]));
            testCase.verifyEmpty(intersect(names, [plan.unknown, plan.toDelete]));
            applyFreshImport(testCase.Folder, 'Backup', 'ERASE', 'Origin', 'test');
            for k = 1:numel(names)
                testCase.verifyTrue(isfile(fullfile(testCase.Folder, names{k})), names{k});
            end
        end

        function testEmptyFolderIsNotAPreviousImport(testCase)
            testCase.writeFile('img_0001.bin');
            testCase.writeFile('info.txt');
            plan = planFreshImport(testCase.Folder);
            testCase.verifyFalse(plan.hasPreviousImport);
            [report, ~] = prepareFreshImport(testCase.Folder, 'Origin', 'test');
            testCase.verifyEmpty(report);
            testCase.verifyEqual(sort(testCase.entries()), sort({'img_0001.bin', 'info.txt'}));
        end

        function testGenBackupZipsThenDeletesAndLogsTheRigLedger(testCase)
            testCase.populateImportedFolder();
            before = numel(UMITRigLedger.read(testCase.Folder).events);

            report = applyFreshImport(testCase.Folder, 'Backup', 'GENBACKUP', 'Origin', 'test');

            testCase.verifyEqual(sort(report.deleted), sort(testCase.derivedNames()));
            testCase.verifyTrue(isfile(report.backupPath));
            unzipped = fullfile(tempname);
            unzip(report.backupPath, unzipped);
            testCase.addTeardown(@() rmdir(unzipped, 's'));
            listing = dir(unzipped);
            testCase.verifyEqual(sort(setdiff({listing.name}, {'.', '..'})), ...
                sort(testCase.derivedNames()));
            remaining = sort(testCase.entries());
            expected = sort([setdiff(testCase.allNames(), testCase.derivedNames()), ...
                {[report.backupPath(numel(testCase.Folder)+2:end)]}]);
            testCase.verifyEqual(remaining, expected);
            info = UMITRigLedger.read(testCase.Folder);
            testCase.verifyEqual(numel(info.events), before + 1);
            testCase.verifyEqual(info.events{end}.type, 'freshImport');
            testCase.verifyTrue(report.rigEvent);
            testCase.verifyFalse(report.projectEvent);
            testCase.verifyFalse(UMITProjectLedger.exists(testCase.Folder), ...
                'an unbound folder gets no project ledger');
        end

        function testEraseMakesNoZipAndBoundFolderLogsTheProjectLedger(testCase)
            testCase.populateImportedFolder();
            u = @() lower(char(java.util.UUID.randomUUID()));
            UMITProjectLedger.bind(testCase.Folder, struct('bindingUUID', u(), ...
                'projectUUID', u(), 'subjectUUID', u(), 'sessionUUID', u(), ...
                'folderRole', 'processedDataFolder'), struct('note', 'x'), 'Origin', 'test');

            report = applyFreshImport(testCase.Folder, 'Backup', 'ERASE', 'Origin', 'test');

            testCase.verifyEmpty(report.backupPath);
            testCase.verifyEqual(numel(dir(fullfile(testCase.Folder, '*.zip'))), 1, ...
                'only the earlier backup');
            testCase.verifyTrue(report.projectEvent);
            info = UMITProjectLedger.read(testCase.Folder);
            testCase.verifyEqual(info.events{end}.type, 'freshImport');
            testCase.verifyEqual(info.state, 'Bound', 'the binding is unchanged');
        end

        function testDefaultArchivesBeforeDeleting(testCase)
            % Pipelines are not refused (decision 2026-10-16): the default
            % ArchiveOldData = true keeps the deleted files in a zip. The
            % gate never prompts, on a desktop or in batch.
            testCase.populateImportedFolder();

            report = prepareFreshImport(testCase.Folder, 'Origin', 'test');

            testCase.verifyEqual(sort(report.deleted), sort(testCase.derivedNames()));
            testCase.verifyNotEmpty(report.backupPath, 'the default zips first');
            testCase.verifyTrue(isfile(report.backupPath));
        end

        function testArchiveAnnouncesItsStartAndEndInTheCommandWindow(testCase)
            testCase.populateImportedFolder();

            output = evalc(['report = applyFreshImport(testCase.Folder, ' ...
                '''Backup'', ''GENBACKUP'', ''Origin'', ''test'');']);

            startAt = strfind(output, 'Archiving the previous data');
            endAt = strfind(output, 'Archive created');
            testCase.verifyNotEmpty(startAt, 'the start of the archive is announced');
            testCase.verifyNotEmpty(endAt, 'the end of the archive is announced');
            testCase.verifyLessThan(startAt(1), endAt(1));
            testCase.verifySubstring(output, report.backupPath);
            testCase.verifySubstring(output, 'Previous data deleted');
        end

        function testEraseAnnouncesTheDeletionWithoutAnArchive(testCase)
            testCase.populateImportedFolder();

            output = evalc(['applyFreshImport(testCase.Folder, ' ...
                '''Backup'', ''ERASE'', ''Origin'', ''test'');']);

            testCase.verifySubstring(output, 'without an archive');
            testCase.verifyEmpty(strfind(output, 'Archive created'));
        end

        function testArchiveOldDataFalseDeletesWithoutZip(testCase)
            testCase.populateImportedFolder();
            zipsBefore = numel(dir(fullfile(testCase.Folder, '*.zip')));

            report = prepareFreshImport(testCase.Folder, 'ArchiveOldData', false, ...
                'Origin', 'test');

            testCase.verifyEmpty(report.backupPath);
            testCase.verifyEqual(numel(dir(fullfile(testCase.Folder, '*.zip'))), zipsBefore);
        end

        function testArchiveOldDataIsTheOnlyPipelineDecision(testCase)
            % One parameter decides a fresh import (Bruno 2026-10-16): the
            % importers declare the logical ArchiveOldData (default true)
            % and no separate AllowFreshImport or backupOpts.
            for importer = {'ImagesClassification', 'importFromTif'}
                info = feval(importer{1}, 'pipelineInfo');
                names = {info.parameters.name};
                testCase.verifyFalse(ismember('AllowFreshImport', names), importer{1});
                testCase.verifyFalse(ismember('backupOpts', names), importer{1});
                archive = info.parameters(strcmp(names, 'ArchiveOldData'));
                testCase.verifyNumElements(archive, 1, importer{1});
                testCase.verifyTrue(islogical(archive.default) && archive.default, importer{1});
                testCase.verifyEqual(sort(archive.allowed), [false true], importer{1});
            end
        end

        function testConfirmationTextFollowsArchiveOldData(testCase)
            testCase.populateImportedFolder();
            testCase.writeFile('userNotes.txt');
            plan = planFreshImport(testCase.Folder);

            kept = formatFreshImportPlan(plan, true);
            testCase.verifySubstring(kept.message, 'already contains imported data');
            testCase.verifySubstring(kept.message, 'archived');
            testCase.verifyEqual(sum(startsWith(kept.details, '  ') ...
                & ismember(strtrim(kept.details), plan.toDelete)), numel(plan.toDelete), ...
                'every file to delete is listed');
            testCase.verifyTrue(any(contains(kept.details, 'userNotes.txt')), ...
                'unknown files are listed as not deleted');

            erased = formatFreshImportPlan(plan, false);
            testCase.verifySubstring(erased.message, 'permanently deletes');
            testCase.verifySubstring(erased.message, 'Archive + Continue');
            testCase.verifyEqual(erased.details, kept.details);
        end

        function testHistoryOutputsAreDeletedButOtherMatFilesAreKept(testCase)
            testCase.writeFile('AcqInfos.mat');
            testCase.writeFile('customResult.mat');
            testCase.writeFile('userData.mat');
            dataHistory = struct('file', {'customResult.mat'}, 'name', {'f'});
            save(fullfile(testCase.Folder, 'dataHistory.mat'), 'dataHistory');

            plan = planFreshImport(testCase.Folder);

            testCase.verifyEqual(sort(plan.toDelete), ...
                sort({'AcqInfos.mat', 'customResult.mat', 'dataHistory.mat'}));
            testCase.verifyEqual(plan.unknown, {'userData.mat'});
        end
    end

    methods
        function populateImportedFolder(testCase)
            for name = testCase.allNames()
                if endsWith(name{1}, filesep)
                    mkdir(fullfile(testCase.Folder, name{1}));
                elseif ~strcmp(name{1}, 'UMITRigLedger.json')
                    testCase.writeFile(name{1});
                end
            end
            UMITRigLedger.writeNoRig(testCase.Folder, 'Origin', 'test');
        end

        function names = derivedNames(~)
            names = {'red.dat', 'green.dat', 'HbO.dat', 'AcqInfos.mat', 'DataParams.mat', ...
                'events.mat', 'dataHistory.mat', 'pipeLog.mat', 'red.mat', 'green_info.mat', ...
                'map.umt', 'cortex.roi', 'registrationQC_2026-10-15_101010.fig', ...
                'registrationQC_2026-10-15_101010.png', 'manualAlignmentReport_20261015_101010.mat', ...
                'ImageAlignmentFailedReport_20261015_101010.txt', 'green_info.txt', 'green.tif', ...
                'red_C1_R1.tif', 'std_speckle.tiff', 'PMTMP_x_y.dat', 'red.dat.aligning.tmp', ...
                'green.dat.aligning.bak', 'pipeErrorLog_20261015.csv', ...
                'red_20261015_ROI_spatialMeasurements.csv'};
        end

        function names = allNames(testCase)
            names = [testCase.derivedNames(), {'img_0001.bin', 'info.txt', 'Comments.txt', ...
                'Snapshot_1.png', 'input_0001.tif', 'UMITRigLedger.json', ...
                'bkp_20260101_000000.zip', 'my_notes.docx', ['userStuff' filesep]}];
        end

        function writeFile(testCase, name)
            fid = fopen(fullfile(testCase.Folder, name), 'w');
            fprintf(fid, 'content of %s', name);
            fclose(fid);
        end

        function names = entries(testCase)
            listing = dir(testCase.Folder);
            listing = listing(~ismember({listing.name}, {'.', '..'}));
            names = {listing.name};
            names([listing.isdir]) = strcat(names([listing.isdir]), filesep);
        end

        function sums = checksums(testCase)
            listing = dir(testCase.Folder);
            listing = listing(~[listing.isdir]);
            sums = cellfun(@(n) computeFileChecksum(fullfile(testCase.Folder, n)), ...
                {listing.name}, 'UniformOutput', false);
        end
    end
end
