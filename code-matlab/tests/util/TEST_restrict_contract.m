function tests = TEST_restrict_contract
% Closed-window selection. See VALIDATION_PLAN.md for assumptions and path.
tests = functiontests(localfunctions);
end

function testTrainIdentityAndMultiplicity(tc)
S = ts({[0;1;1;2;3;4;5;6], 9, zeros(0,1)}, {'A','B','C'});
% Overlap at 2..3 and touching at 4 do not create new observations.
[out, keep] = restrict(S, iv([1 3; 2 4; 4 5]));
tc.verifyEqual(out.t, {[1;1;2;3;4;5], zeros(0,1), zeros(0,1)});
tc.verifyEqual(out.label, S.label);
tc.verifyEqual(keep, {logical([0;1;1;1;1;1;1;0]), false, false(0,1)});
end

function testNoTrainsOneOutput(tc)
out = restrict(ts(), 0, 1);
tc.verifyEqual(out.t, {});
tc.verifyEqual(out.label, {});
end

function testNoTrainsTwoOutputs(tc)
% No trains implies no mask entries. Both outputs must still be defined.
[out, keep] = restrict(ts(), 0, 1);
tc.verifyEmpty(out.t);
tc.verifyClass(keep, 'cell');
tc.verifyEmpty(keep);
end

function testPointWindowAndPrecision(tc)
% A large clock value away from a power of two has equal spacing on either side.
t = 1000000;
S = ts({[t-eps(t); t; t+eps(t)]}, {'unit'});
[out, keep] = restrict(S, t, t);
tc.verifyEqual(out.t, {t});
tc.verifyEqual(keep, {[false;true;false]});
end

function testDisjointWindowsAndMetadata(tc)
x = tsd((0:5)', [10 11 NaN 13 14 15; 20 21 22 23 24 25], {'x','y'}, 'cm');
w = iv([1 2; 4 5]);
[y, mask] = restrict(x, w);
z = restrict(x, [1 4], [2 5]);
tc.verifyEqual(y.tvec, [1;2;4;5]);
tc.verifyEqual(mask, logical([0;1;1;0;1;1]));
tc.verifyEqual(y.data, [11 NaN 14 15; 21 22 24 25]);
tc.verifyEqual(y.label, x.label);
tc.verifyEqual(y.units, 'cm');
tc.verifyEqual(z.data, y.data);
tc.verifyEqual(z.tvec, y.tvec);
tc.verifyEqual(y.cfg.history.mfun, [x.cfg.history.mfun; {'restrict'}]);
tc.verifyEqual(y.cfg.history.cfg(1), x.cfg.history.cfg);
tc.verifyEqual(y.cfg.history.cfg{end}.iv, w);
end

function testEmptyWindows(tc)
S = ts({[1;2]}, {'unit'});
s = restrict(S, iv());
tc.verifyEqual(s.t, {zeros(0,1)});
x = tsd([1;2], [2 3;4 5]);
[y, mask] = restrict(x, iv());
tc.verifySize(y.data, [2 0]);
tc.verifySize(y.tvec, [0 1]);
tc.verifyEqual(mask, false(2,1));
a = restrict(iv([1 2]), iv());
tc.verifyEmpty(a.tstart);
tc.verifyEmpty(a.tend);
end

function testSingletonSample(tc)
x = tsd(2, [17;19]);
y = restrict(x, 1, 2);
tc.verifyEqual(y.tvec, 2);
tc.verifyEqual(y.data, [17;19]);
end

function testRowTimesAndIdempotence(tc)
x = tsd(0:4, [3 1 4 1 5]);
[y, mask] = restrict(x, 1, 3);
tc.verifyEqual(mask, logical([0 1 1 1 0]));
tc.verifyEqual(y.tvec, [1 2 3]);
tc.verifyEqual(y.data, [1 4 1]);
z = restrict(y, 1, 3);
tc.verifyEqual(z.tvec, y.tvec);
tc.verifyEqual(z.data, y.data);
end

function testWholeIntervalsAndAnnotations(tc)
events = iv([0 2; 3 4; 6 7; 8 10]);
events.usr.power = [12;14;15;18];
events.usr.id = {'a';'b';'c';'d'};
% The first and last overlap only partially. Neither should be clipped.
[out, mask] = restrict(events, 1, 9);
tc.verifyEqual(mask, [false;true;true;false]);
tc.verifyEqual([out.tstart out.tend], [3 4;6 7]);
tc.verifyEqual(out.usr.power, [14;15]);
tc.verifyEqual(out.usr.id, {'b';'c'});
end

function testExactIntervalAndEmptyInput(tc)
a = restrict(iv([2 3]), 2, 3);
tc.verifyEqual([a.tstart a.tend], [2 3]);
[b, mask] = restrict(iv(), 2, 3);
tc.verifyEmpty(b.tstart);
tc.verifyEmpty(b.tend);
tc.verifyEmpty(mask);
end

function testWindowOrderDoesNotChangeMembership(tc)
S = ts({(-2:3)'}, {'A'});
a = restrict(S, iv([-2 -1; 2 3]));
b = restrict(S, iv([2 3; -2 -1]));
tc.verifyEqual(a.t, {[-2;-1;2;3]});
tc.verifyEqual(b.t, a.t);
end
