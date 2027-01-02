from fractions import Fraction as F
a=F(197,300)-(F('.6')+F('.09')/F('.7')-F('.153'))
b=F(1,6)-(F('.2')+F('.01')/F('.9')-F('.1'))
assert a==F(1703,21000) and b==F(1,18)
assert a>F('.08') and F('.08')/(2*F('.65')/(1-F('.65')))>F('.021')
assert b>F('.055') and F('.055')/(2*F('.55')/(1-F('.55')))>F('.022')
print(a,b,'PASS exact rational localization margins')
