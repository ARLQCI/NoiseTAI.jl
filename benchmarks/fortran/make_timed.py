# Insert timers around the trace loop of noise_TAI.f and stop before FFT and file output.
src = open('noise_TAI.f', encoding='latin-1', newline='').read().replace('\r','').split('\n')
out = []
state = 0
for line in src:
    if line.startswith('      CHARACTER*64 filein'):
        out += ['      INTEGER*8 ic0,ic1,icr,ictot,icA,icB', '      CHARACTER*64 dumpf']
    if line.strip() == 'nsct1=0' and state == 0:
        out += ['      ictot=0', '      CALL SYSTEM_CLOCK(icA,icr)']; state = 1
    if line.strip() == 'time=0d0' and state == 1:
        out += ['        CALL SYSTEM_CLOCK(ic0)']; state = 2
    out.append(line)
    if line.startswith('c Leave imaginary part'):
        state = 3
    elif state == 3 and line.strip() == 'ENDDO':
        out += ['        CALL SYSTEM_CLOCK(ic1)', '        ictot=ictot+(ic1-ic0)']; state = 4
    elif line.startswith('c End populating oscillators'):
        out += ["      CALL SYSTEM_CLOCK(icB)",
                "      WRITE(*,'(A,3(1X,F14.6),2(1X,E24.16))') 'TIMING',",
                "     +  DFLOAT(ictot)/DFLOAT(icr),DFLOAT(icB-icA)/DFLOAT(icr),",
                "     +  1d9*DFLOAT(ictot)/DFLOAT(icr)/DFLOAT(nsmax)/DFLOAT(ntmax),",
                "     +  SUM(twaver(1:ntmax)**2),SUM(xwaver(1:ntmax)**2)",
                "      CALL GET_ENVIRONMENT_VARIABLE('DUMPF',dumpf)",
                "      IF (LEN_TRIM(dumpf).GT.0) THEN",
                "       OPEN(unit=77,file=dumpf,form='unformatted',",
                "     +   access='stream',status='replace')",
                "       WRITE(77) osc(1:3,1:nsmax),twaver(1:ntmax),xwaver(1:ntmax)",
                "       CLOSE(77)",
                "      ENDIF",
                "      IF (ictot.GE.0) STOP"]
assert state == 4
open('noise_timed.f', 'w', encoding='latin-1').write('\n'.join(out))
