# Edge of the vibrational island on v = 0 at xi = -0.5. Build ../src/section_orbit first and run inside scripts/.
import subprocess,math
def vib(p,K,g,s):
    o=subprocess.run(['../src/section_orbit',str(K),str(g),'0',repr(math.sqrt(4-p*p)),str(s),'.01'],capture_output=True,text=True).stdout
    return 'ESC' not in o and float(o.split('max|v|=')[1][:5])<.5
for K,g in ((.6,0),(.8,.0031622776601683794),(.8,0)):
    for s in (5000,40000):
        # scan (edge of KAM region may be ragged): largest p such that all below on the scan are vibrational
        P=[.79+.001*i for i in range(75)];r=[vib(p,K,g,s) for p in P];i=r.index(False);print(K,g,s,'edge between %.3f and %.3f'%(P[i-1],P[i]),'later vibrational:',sum(r[i:]),flush=True)
