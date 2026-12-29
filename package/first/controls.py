"""Three false inequalities, each of which must be rejected at the centre."""
from pathlib import Path
source = (Path(__file__).resolve().parent/'strip.py').read_text().split("    cover(100,5,8")[0]
changes = [("cmp(2,'.85')","cmp(2,'.70')",'signs'),
           ("2*heat*heat>Ball('.00030')","2*heat*heat>Ball('.00040')",'heat margin'),
           ('>4*(g-b)','>5*(g-b)','ratio')]
for old,new,label in changes:
    if source.count(old)!=1:
        raise ArithmeticError('source')
    try:
        exec(compile(source.replace(old,new),'control','exec'),{'__name__':'__main__'})
    except ArithmeticError as err:
        if str(err)!=label:
            raise
        print('rejected as required:',label)
    else:
        raise ArithmeticError('control accepted')
