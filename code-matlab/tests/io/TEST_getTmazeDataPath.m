function tests = TEST_getTmazeDataPath
% Synthetic folders only. The fallback resolver never visits a real data tree.
tests = functiontests(localfunctions);
end

function setup(testCase)
import matlab.unittest.fixtures.*
tmp = testCase.applyFixture(TemporaryFolderFixture);
root = tmp.Folder;
fallback = fullfile(root,'fallback');
mkdir(fullfile(fallback,'R064','default'))
fid = fopen(fullfile(fallback,'getBaseFP.m'),'w');
fprintf(fid,'function p = getBaseFP\np = fileparts(mfilename(''fullpath''));\nend\n');
fclose(fid);
testCase.applyFixture(PathFixture(fallback))
testCase.assertEqual(which('getBaseFP'),fullfile(fallback,'getBaseFP.m'))
testCase.applyFixture(CurrentFolderFixture(root))
testCase.TestData.root = root;
end

function testExplicitRoot(testCase)
root = fullfile(testCase.TestData.root,'my data');
session = fullfile(root,'R064','included');
mkdir(session)
mkdir(fullfile(root,'R064','no_metadata'))
mkdir(fullfile(root,'R064','missing_event'))
touch(fullfile(session,'test-metadata.mat'))
touch(fullfile(session,'test-candidates.mat'))
touch(fullfile(session,'test.nev'))
touch(fullfile(root,'R064','missing_event','test-metadata.mat'))
cfg.rats = {'R064'};
cfg.userpath = root;
here = pwd;
testCase.verifyEqual(sort(getTmazeDataPath(cfg)), ...
    {session; fullfile(root,'R064','missing_event')})
cfg.requireEvents = 1;
testCase.verifyEqual(getTmazeDataPath(cfg),{session})
cfg.requireEvents = 0;
cfg.requireCandidates = 1;
testCase.verifyEqual(getTmazeDataPath(cfg),{session})
testCase.verifyEqual(pwd,here)
end

function testFallback(testCase)
cfg.rats = {'R064'};
cfg.requireMetadata = 0;
expected = {fullfile(testCase.TestData.root,'fallback','R064','default')};
testCase.verifyEqual(getTmazeDataPath(cfg),expected)
cfg.userpath = '';
testCase.verifyEqual(getTmazeDataPath(cfg),expected)
end

function testRelativeRoot(testCase)
here = pwd;
mkdir(fullfile(here,'data','R064','one'))
mkdir(fullfile(here,'data','synthetic','two'))
cfg.rats = {'R064','synthetic'};
cfg.userpath = 'data';
cfg.requireMetadata = 0;
testCase.verifyEqual(getTmazeDataPath(cfg), ...
    {fullfile(here,'data','R064','one'); fullfile(here,'data','synthetic','two')})
testCase.verifyEqual(pwd,here)
end

function testSingleSession(testCase)
cfg.userpath = testCase.TestData.root;
cfg.sessions = {'R064-2015-04-20'};
day = fullfile(cfg.userpath,'R064',cfg.sessions{1});
mkdir(day)
touch(fullfile(day,'test-metadata.mat'))
other = [day '-extra'];
mkdir(other)
touch(fullfile(other,'test-metadata.mat'))
here = pwd;
testCase.verifyEqual(getTmazeDataPath(cfg),{day})
cfg.requireEvents = 1;
testCase.verifyEqual(getTmazeDataPath(cfg),{})
testCase.verifyEqual(pwd,here)
end

function testSeveralSessions(testCase)
cfg.userpath = testCase.TestData.root;
cfg.sessions = {'R900-2000-01-01','R901-2000-01-02','R900-2000-01-03'};
day1 = fullfile(cfg.userpath,'R900',cfg.sessions{1});
day2 = fullfile(cfg.userpath,'R901',cfg.sessions{2});
mkdir(day1)
mkdir(day2)
mkdir(fullfile(cfg.userpath,'R900',cfg.sessions{3}))
touch(fullfile(day1,'test-metadata.mat'))
touch(fullfile(day2,'test-metadata.mat'))
testCase.verifyEqual(getTmazeDataPath(cfg),{day1; day2})
cfg.rats = {'R901'};
testCase.verifyEqual(getTmazeDataPath(cfg),{day2})
end

function testAbsentAndEmptySelections(testCase)
cfg.userpath = testCase.TestData.root;
cfg.requireMetadata = 0;
day = fullfile(cfg.userpath,'R064','R064-2015-04-20');
mkdir(day)
cfg.sessions = {'R064-2015-04-21'; 'R999-2000-01-01'};
testCase.verifyEqual(getTmazeDataPath(cfg),{})
cfg.rats = {'R064'};
cfg.sessions = {};
testCase.verifyEqual(getTmazeDataPath(cfg),{day})
cfg.sessions = 'R064-2015-04-20';
testCase.verifyError(@() getTmazeDataPath(cfg),'getTmazeDataPath:InvalidSessions')
end

function touch(file)
fid = fopen(file,'w');
fclose(fid);
end
