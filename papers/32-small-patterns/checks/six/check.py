"""Exact checks used by the C00 paper. Run without -O."""
if not __debug__:
    raise RuntimeError('Assertions are required.')
import upper
import lower
import components
if __name__=='__main__':
    upper.check()
    lower.check('through7.csv',7)
    lower.check('through8.csv',8)
    lower.check()
    components.check()
    print('All checks passed.')
