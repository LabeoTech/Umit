classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestCalculateMaxChunkSize < matlab.unittest.TestCase
    %TESTCALCULATEMAXCHUNKSIZE Fallback + warning behavior on chunk-calc failure (TASK 5.1).
    %
    %   Covers both failure branches of calculateMaxChunkSize: a failed RAM
    %   query and a successful query that leaves no usable RAM. Both must
    %   fall back to the fixed 128 MB conservative budget, warn with a
    %   distinct ID, and never return [].
    %
    %   RAM is mocked by shadowing the PCWIN64 `memory` built-in with
    %   mocks/memory.m, controlled via environment variables. These tests
    %   only run on PCWIN64.

    properties (Constant)
        FallbackBudgetBytes = 128 * 1024 * 1024
    end

    properties
        RepoRoot
        MocksFolder
    end

    methods (TestClassSetup)
        function configurePath(testCase)
            testFolder = fileparts(mfilename('fullpath'));
            testCase.RepoRoot = fileparts(fileparts(fileparts(testFolder)));
            testCase.MocksFolder = fullfile(testFolder, 'mocks');

            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(testCase.RepoRoot, 'subFunc')));
        end
    end

    methods (TestMethodSetup)
        function requireMemoryShadowingPlatform(testCase)
            testCase.assumeEqual(computer, 'PCWIN64', ...
                'RAM-query mocking relies on shadowing the PCWIN64 memory() built-in.');
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(testCase.MocksFolder));
        end
    end

    methods (Test)
        function testRAMQueryFailureFallsBackToProportionateBudget(testCase)
            testCase.mockMemoryFails();
            requiredBytes = 5 * testCase.FallbackBudgetBytes;
            expectedChunks = 5;

            [nChunks, warnId, warnMsg] = testCase.callWithLastWarning(requiredBytes);

            testCase.verifyEqual(warnId, 'Umitoolbox:calculateMaxChunkSize:RAMQueryFailed');
            testCase.verifySubstring(warnMsg, sprintf('%d', testCase.FallbackBudgetBytes / (1024*1024)));
            testCase.verifySubstring(warnMsg, sprintf('%d', expectedChunks));
            testCase.verifyEqual(nChunks, expectedChunks);
        end

        function testRAMQueryFailureSmallInputStaysSingleChunk(testCase)
            testCase.mockMemoryFails();
            requiredBytes = testCase.FallbackBudgetBytes / 4;

            [nChunks, warnId] = testCase.callWithLastWarning(requiredBytes);

            testCase.verifyEqual(warnId, 'Umitoolbox:calculateMaxChunkSize:RAMQueryFailed');
            testCase.verifyEqual(nChunks, 1);
        end

        function testNoUsableRAMFallsBackToProportionateBudget(testCase)
            testCase.mockMemoryFixed(1e9, 0);
            requiredBytes = 5 * testCase.FallbackBudgetBytes;
            expectedChunks = 5;

            [nChunks, warnId, warnMsg] = testCase.callWithLastWarning(requiredBytes);

            testCase.verifyEqual(warnId, 'Umitoolbox:calculateMaxChunkSize:NoUsableRAM');
            testCase.verifySubstring(warnMsg, sprintf('%d', testCase.FallbackBudgetBytes / (1024*1024)));
            testCase.verifySubstring(warnMsg, sprintf('%d', expectedChunks));
            testCase.verifyEqual(nChunks, expectedChunks);
        end

        function testNoUsableRAMSmallInputStaysSingleChunk(testCase)
            testCase.mockMemoryFixed(1e9, 0);
            requiredBytes = testCase.FallbackBudgetBytes / 4;

            [nChunks, warnId] = testCase.callWithLastWarning(requiredBytes);

            testCase.verifyEqual(warnId, 'Umitoolbox:calculateMaxChunkSize:NoUsableRAM');
            testCase.verifyEqual(nChunks, 1);
        end

        function testChunkCountFollowsTheUsableRAM(testCase)
            % total 10e9, available 8e9: usable = min(8e9, 0.7 x 10e9) - reserve x 10e9.
            testCase.mockMemoryFixed(10e9, 8e9);

            % reserve 0.2 -> usable 5e9; 12e9 bytes plan ceil(2.4) = 3 chunks
            testCase.verifyEqual(calculateMaxChunkSize(12e9, 1, 0.2), 3);
            % default reserve is 0.2
            testCase.verifyEqual(calculateMaxChunkSize(12e9, 1), 3);
            % reserve 0.1 -> usable 6e9; exactly 12e9 plans 2 chunks
            testCase.verifyEqual(calculateMaxChunkSize(12e9, 1, 0.1), 2);
            % the size factor multiplies the footprint: 4e9 x 3 = 12e9
            testCase.verifyEqual(calculateMaxChunkSize(4e9, 3, 0.1), 2);
            % an input that fits stays one chunk
            testCase.verifyEqual(calculateMaxChunkSize(1e9, 1, 0.2), 1);
        end

        function testTheCapOnTotalRAMBoundsALargeFreeRAM(testCase)
            % available 9.9e9 of 10e9 total: the 70% cap (7e9) applies, not the free RAM.
            testCase.mockMemoryFixed(10e9, 9.9e9);
            testCase.verifyEqual(calculateMaxChunkSize(10e9, 1, 0.2), 2);   % usable 5e9
        end

        function testNoUsableRAMNeverReturnsEmpty(testCase)
            % Regression guard for the original defect: usable RAM at/below
            % zero used to return [] with no warning, silently zero-filling
            % chunked output.
            testCase.mockMemoryFixed(1e9, 0);

            nChunks = calculateMaxChunkSize(1024, 1, 0.2);

            testCase.verifyNotEmpty(nChunks);
            testCase.verifyGreaterThanOrEqual(nChunks, 1);
        end
    end

    methods (Access = private)
        function mockMemoryFails(testCase)
            import matlab.unittest.fixtures.EnvironmentVariableFixture
            testCase.applyFixture(EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_MODE', 'fail'));
        end

        function mockMemoryFixed(testCase, totalRAM, availableRAM)
            import matlab.unittest.fixtures.EnvironmentVariableFixture
            testCase.applyFixture(EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_MODE', 'fixed'));
            testCase.applyFixture(EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_TOTAL', num2str(totalRAM, '%d')));
            testCase.applyFixture(EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_AVAILABLE', num2str(availableRAM, '%d')));
        end

        function [nChunks, warnId, warnMsg] = callWithLastWarning(~, requiredBytes)
            lastwarn('');
            nChunks = calculateMaxChunkSize(requiredBytes, 1, 0.2);
            [warnMsg, warnId] = lastwarn();
        end
    end
end
