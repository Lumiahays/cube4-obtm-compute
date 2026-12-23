"""Slower direct transitions vs. compressed failure-link DP, layer by layer."""
import verify
import fast

if __name__=='__main__':
    if not __debug__: raise SystemExit('Remove -O to enable checks')
    for files in [('six.txt',), ('six.txt','seven.txt')]:
        forbidden=verify.check(files)
        direct=verify.count(forbidden,35)
        assert direct==fast.count(forbidden,35)
        print('all 36 coefficients agree',files)
        verify.report(direct)
