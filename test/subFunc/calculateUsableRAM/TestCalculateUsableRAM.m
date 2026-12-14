classdef (SharedTestFixtures = {UMITTemporaryRootFixture}) TestCalculateUsableRAM < matlab.unittest.TestCase
    %TESTCALCULATEUSABLERAM The shared definition of usable RAM.
    %
    %   usable = min(available, maxUsableFraction * total) - reserveFraction * total
    %
    %   RAM is mocked by shadowing the PCWIN64 `memory` built-in with the
    %   mock of test/subFunc/calculateMaxChunkSize/mocks (queryRAM calls it).
    %   These tests only run on PCWIN64.

    properties (Constant)
        GB = 2^30
    end

    properties
        RepoRoot
    end

    methods (TestClassSetup)
        function configurePath(testCase)
            testFolder = fileparts(mfilename('fullpath'));
            testCase.RepoRoot = fileparts(fileparts(fileparts(testFolder)));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(testCase.RepoRoot, 'subFunc')));
        end
    end

    methods (TestMethodSetup)
        function requireMemoryShadowingPlatform(testCase)
            testCase.assumeEqual(computer, 'PCWIN64', ...
                'RAM-query mocking relies on shadowing the PCWIN64 memory() built-in.');
            mocks = fullfile(testCase.RepoRoot, 'test', 'subFunc', 'calculateMaxChunkSize', 'mocks');
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(mocks));
        end
    end

    methods (Test)
        function theDefaultsAreAReserveOfTwentyPercentAndACapOfSeventy(testCase)
            testCase.mockMemoryFixed(64, 60);
            [usable, avail, total] = calculateUsableRAM();
            testCase.verifyEqual(avail, 60 * testCase.GB);
            testCase.verifyEqual(total, 64 * testCase.GB);
            % min(60, 0.7 * 64 = 44.8) - 0.2 * 64 = 32
            testCase.verifyEqual(usable, (44.8 - 12.8) * testCase.GB, 'RelTol', 1e-12);
        end

        function freeRamBelowTheCapDecidesTheBudget(testCase)
            testCase.mockMemoryFixed(64, 30);
            usable = calculateUsableRAM(0.1, 0.7);
            % min(30, 44.8) - 6.4
            testCase.verifyEqual(usable, (30 - 6.4) * testCase.GB, 'RelTol', 1e-12);
        end

        function theCapDecidesWhenFreeRamIsLarge(testCase)
            testCase.mockMemoryFixed(64, 63);
            usable = calculateUsableRAM(0.3, 0.5);
            % min(63, 32) - 19.2
            testCase.verifyEqual(usable, (32 - 19.2) * testCase.GB, 'RelTol', 1e-12);
        end

        function aReserveLargerThanTheBudgetGivesANonPositiveResult(testCase)
            testCase.mockMemoryFixed(64, 5);
            usable = calculateUsableRAM(0.2);
            testCase.verifyLessThanOrEqual(usable, 0);
            testCase.verifyNotEmpty(usable);
        end

        function anUnmeasurableMachineGivesAnEmptyResult(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_MODE', 'fail'));
            [usable, avail, total] = calculateUsableRAM();
            testCase.verifyEmpty(usable);
            testCase.verifyEmpty(avail);
            testCase.verifyEmpty(total);
        end

        function invalidFractionsAreRefused(testCase)
            testCase.mockMemoryFixed(64, 60);
            testCase.verifyError(@() calculateUsableRAM(-0.1), 'MATLAB:validators:mustBeGreaterThanOrEqual');
            testCase.verifyError(@() calculateUsableRAM(1), 'MATLAB:validators:mustBeLessThan');
            testCase.verifyError(@() calculateUsableRAM(0.2, 0), 'MATLAB:validators:mustBePositive');
            testCase.verifyError(@() calculateUsableRAM(0.2, 1.5), 'MATLAB:validators:mustBeLessThanOrEqual');
        end
    end

    methods (Access = private)
        function mockMemoryFixed(testCase, totalGB, availableGB)
            import matlab.unittest.fixtures.EnvironmentVariableFixture
            testCase.applyFixture(EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_MODE', 'fixed'));
            testCase.applyFixture(EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_TOTAL', num2str(totalGB * testCase.GB, '%d')));
            testCase.applyFixture(EnvironmentVariableFixture( ...
                'UMIT_TEST_MOCK_MEMORY_AVAILABLE', num2str(availableGB * testCase.GB, '%d')));
        end
    end
end
