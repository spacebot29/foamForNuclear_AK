#!/bin/bash
#------------------------------------------------------------------------------
# Functions and variables shared by the setup scripts of the regression cases
# (tests/regression/<module>/<case>/setup), which source this file and then
# call the function of their case. Each function edits the copy of a tutorial
# in the current directory; a line "not patched" on its output marks an edit
# that found nothing to change (common/runCase fails the case).
#------------------------------------------------------------------------------

declare -- XSROD_MESH=$'"blocks": [["reflector", -1.0985, -0.5985, 150], ["core", -0.5985, 0.20214238410596027, 101],\n                    ["follower", 0.20214238410596027, 0.5985, 50], ["rod", 0.5985, 1.0985, 150]]'
declare -- XSROD_STATES="\"states\": [{\"name\": \"reference\", \"zones\": [\"reflector\", \"core\", \"follower\", \"rod\"]}]"
declare -- XSROD_ZONES=$'"zones": {"reflector": {}, "core": {},\n  "follower": {"like": "core", "IV": 9.9e-08, "fuelFraction": 0.7, "secondaryPowerVolumeFraction": 0.3,\n               "fractionToSecondaryPower": 0.05, "discFactor": 0.9,\n               "Beta": [1.4463e-04, 1.219322e-03, 9.42362e-04, 2.37814e-03, 8.90974e-04, 1.91703e-04],\n               "lambda": [0.02, 0.04, 0.2, 0.5, 2.0, 12.0]},\n  "rod": {"like": "reflector", "D": 0.15, "sigmaRemoval": 20.0, "IV": 3.3e-08, "fuelFraction": 0.1,\n          "secondaryPowerVolumeFraction": 0.9, "fractionToSecondaryPower": 0.2, "discFactor": 1.2,\n          "Beta": [3.0e-05, 3.0e-04, 2.0e-04, 6.0e-04, 2.0e-04, 5.0e-05], "lambda": [0.01, 0.02, 0.08, 0.3, 1.0, 8.0]}}'

_addNeutroSolver () 
{ 
    python3 - "$1" "$2" <<'PYEOF'
import sys
f = 'system/neutroRegion/fvSolution'
s = open(f).read()
i = s.index('solvers')
j = s.index('{', i)
body = sys.argv[2].replace('\\n', '\n')
entry = '\n    "%s"\n    {\n%s    }\n' % (sys.argv[1], body)
open(f, 'w').write(s[:j + 1] + entry + s[j + 1:])
PYEOF

}

_addSolverAt () 
{ 
    python3 - "$1" "$2" "$3" <<'PYEOF'
import sys
f, name, body = sys.argv[1], sys.argv[2], sys.argv[3].replace('\\n', '\n')
s = open(f).read()
i = s.index('solvers'); j = s.index('{', i)
open(f, 'w').write(s[:j + 1] + '\n    "%s"\n    {\n%s    }\n' % (name, body) + s[j + 1:])
PYEOF

}

_cn () 
{ 
    sed -i -E '/ddtSchemes/,/\}/ s/^(\s*default\s+)Euler;/\1CrankNicolson 0.9;/' "$1";
    grep -q 'CrankNicolson 0.9;' "$1" || echo "CN not patched: $1" 1>&2
}

_godivaBox () 
{ 
    rm -rf constant/neutroRegion/polyMesh 0/neutroRegion/polyMesh 0/neutroRegion/cellToRegion;
    cat > system/neutroRegion/blockMeshDict <<'EOB'
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      blockMeshDict;
}
scale 1;
vertices
(
    (-0.0874 -0.0874 -0.0874) (0.0874 -0.0874 -0.0874)
    (0.0874 0.0874 -0.0874) (-0.0874 0.0874 -0.0874)
    (-0.0874 -0.0874 0.0874) (0.0874 -0.0874 0.0874)
    (0.0874 0.0874 0.0874) (-0.0874 0.0874 0.0874)
);
blocks ( hex (0 1 2 3 4 5 6 7) uranium (10 10 10) simpleGrading (1 1 1) );
edges ();
boundary ();
defaultPatch { name defaultFaces; type patch; }
EOB

}

_godivaBoxEmpty () 
{ 
    local nx=$1 ny=$2 nz=$3 faces="" c;
    shift 3;
    for c in "$@";
    do
        case $c in 
            x)
                faces="$faces (0 4 7 3) (1 2 6 5)"
            ;;
            y)
                faces="$faces (0 1 5 4) (3 7 6 2)"
            ;;
            z)
                faces="$faces (0 3 2 1) (4 5 6 7)"
            ;;
        esac;
    done;
    _godivaBox;
    sed -i -E "s/\(10 10 10\)/($nx $ny $nz)/; s/^boundary \(\);/boundary\n(\n    emptyFaces { type empty; faces ($faces); }\n);/" system/neutroRegion/blockMeshDict
}

_godivaTight () 
{ 
    foamDictionary system/controlDict -entry endTime -set $1 > /dev/null;
    foamDictionary system/controlDict -entry writeInterval -set $1 > /dev/null;
    python3 -I - <<'PYEOF'
import re
p = 'system/neutroRegion/fvSolution'; s = open(p).read()
for key, tol in (('angularFlux.*', '1e-14'), ('prec.*', '1e-30')):
    i = s.index('"' + key); j = s.index('{', i); k = s.index('}', j)
    b = re.sub(r'(\n\s*tolerance\s+)[^;]*;', r'\g<1>%s;' % tol, s[j:k])
    b = re.sub(r'(\n\s*relTol\s+)[^;]*;', r'\g<1>0;', b)
    s = s[:j] + b + s[k:]
open(p, 'w').write(s)
PYEOF

}

_meshDefEntry () 
{ 
    printf '\nmeshDeformation\n{\n    neutroRegion\n    {\n        displacementField   disp;\n    }\n}\n' >> $1
}

_msfrAdjointSolvers () 
{ 
    python3 - <<'PYEOF'
f = 'rootCase/system/neutroRegion/fvSolution'
s = open(f).read()
i = s.index('solvers'); j = s.index('{', i)
add = """
    "adjointFlux.*"
    {
        solver PCG;
        preconditioner DIC;
        tolerance 1e-6;
        relTol 1e-3;
    }
    "adjointPrec.*"
    {
        solver PBiCG;
        preconditioner DILU;
        tolerance 1e-6;
        relTol 1e-3;
    }
"""
open(f, 'w').write(s[:j + 1] + add + s[j + 1:])
PYEOF

}

_msfrAlb2 () 
{ 
    python3 - <<'PYEOF'
import re
s = open('rootCase/0/neutroRegion/defaultFlux').read()
s, n1 = re.subn(r'(object\s+)defaultFlux;', r'\1defaultFlux2;', s, count=1)
s, n2 = re.subn(r'forSecondMoment\s+0;', 'forSecondMoment 1;', s)
assert (n1, n2) == (1, 4), (n1, n2)
open('rootCase/0/neutroRegion/defaultFlux2', 'w').write(s)
PYEOF

    grep -c 'forSecondMoment 1;' rootCase/0/neutroRegion/defaultFlux2 | grep -q 4 || echo "$1: defaultFlux2 not patched" 1>&2
}

_msfrSolid () 
{ 
    _msfrSolver $1;
    sed -i -E 's/^(\s*liquidFuel\s+)true;/\1false;/' rootCase/constant/neutroRegion/neutronicsProperties;
    grep -q 'liquidFuel *false;' rootCase/constant/neutroRegion/neutronicsProperties || echo "msfr solid: not patched" 1>&2
}

_msfrSolver () 
{ 
    patch_msfr;
    sed -i -E "s/^(\s*neutroRegion\s+)diffusionNeutronics;/\1$1;/" dictionaries/steadyState/regionsDict_steadyStateEN dictionaries/transient/regionsDict;
    grep -q "neutroRegion *$1;" dictionaries/steadyState/regionsDict_steadyStateEN || echo "msfr variant: regionsDict not patched" 1>&2
}

_msfrTransient10ms () 
{ 
    sed -i -E 's/^endTimeTransient=7$/endTimeTransient=6.01/' Allrun;
    sed -i -E '/setTransient\(\)/,/^\}/ s/(-entry adjustTimeStep -set )true/\1false/' Allrun;
    sed -i -E '/setTransient\(\)/,/^\}/ s/(-entry writeInterval -set )1(\s*)$/\10.005\2/' Allrun;
    grep -q '^endTimeTransient=6.01$' Allrun || echo "msfr 10 ms: endTime not patched" 1>&2;
    grep -q 'adjustTimeStep -set false' Allrun || echo "msfr 10 ms: adjustTimeStep not patched" 1>&2;
    grep -q 'writeInterval -set 0.005' Allrun || echo "msfr 10 ms: writeInterval not patched" 1>&2
}

_msrLoop () 
{ 
    _msrStageHead;
    cat >> Allrun_harness <<'EOS'
printf 'externalReactivityTimeProfile\n{\n    type        table;\n    table       table\n    (\n        (   0   0.0001    )\n    );\n}\n' >> $c/constant/neutroRegion/nuclearData
python3 -I - $c/system/regionsDict MAXRESIDUAL <<'PYEOF'
import re, sys
p = sys.argv[1]
s = open(p).read()
new = '''regionSolvers
{
    Level_0
    {
        Level_1     picardLoop;
    }
    Level_1
    {
        subSolvers
        {
            fluidRegion     onePhase;
            neutroRegion    pointKinetics;
        }
        maxResidual     %s;
        maxIterations   3;
    }
}
''' % sys.argv[2]
s, n = re.subn(r'regionSolvers\s*\{\s*Level_0\s*\{[^}]*\}\s*\}\n', new, s)
assert n == 1
open(p, 'w').write(s)
PYEOF
EOS

    sed -i "s/ MAXRESIDUAL <<'PYEOF'$/ $1 <<'PYEOF'/" Allrun_harness
    grep -q "regionsDict $1 <<'PYEOF'" Allrun_harness || echo "_msrLoop: maxResidual not patched" 1>&2;
    _msrStageRun 'GeN-Foam -case $c'
}

_msrStageHead () 
{ 
    sed -i -E 's/^cases=.*/cases="steadyState transient"/' Allrun;
    sed -i -E '/^setTransient\(\)/,/^\}/ s/(-entry endTime -set )400$/\1100/' Allrun;
    grep -q '^cases="steadyState transient"$' Allrun || echo "lf variant: cases not patched" 1>&2;
    awk '/^setTransient\(\)/,/^\}/' Allrun | grep -q 'endTime -set 100$' || echo "lf variant: endTime not patched" 1>&2;
    cat > Allrun_harness <<'EOS'
#!/bin/bash
cd ${0%/*} || exit 1
./Allrun || exit 1
s=transient
c=lfStage
rm -rf $c; mkdir -p $c
cp -r $s/constant $s/system $s/100 $c/
rm -f $c/100/neutroRegion/U_
sed -i -E 's/^(endTime\s+).*;/\1100.03;/; s/^(deltaT\s+).*;/\10.001;/; s/^(adjustTimeStep\s+).*;/\1false;/; s/^(writeInterval\s+).*;/\11;/; s/^(writeControl\s+).*;/\1timeStep;/' $c/system/controlDict
EOS

}

_msrStageRun () 
{ 
    echo "{ $1 2>&1; echo \$? > \$c/log.exitGeN-Foam; } > \$c/log.GeN-Foam" >> Allrun_harness;
    echo 'exit $(cat $c/log.exitGeN-Foam)' >> Allrun_harness;
    chmod +x Allrun_harness
}

_pkStage () 
{ 
    sed -i -E 's/^cases=.*/cases="steadyState transientNoDriveline"/' Allrun;
    sed -i -E '/setTransientNoDriveline\(\)/,/^\}/ s/(-entry endTime -set )200$/\1100/' Allrun;
    grep -q '^cases="steadyState transientNoDriveline"$' Allrun || echo "pk variant: cases not patched" 1>&2;
    awk '/setTransientNoDriveline\(\)/,/^\}/' Allrun | grep -q 'endTime -set 100$' || echo "pk variant: endTime not patched" 1>&2;
    cat > Allrun_harness <<'EOS'
#!/bin/bash
cd ${0%/*} || exit 1
./Allrun || exit 1
s=transientNoDriveline
c=pkStage
rm -rf $c; mkdir -p $c/100
cp -r $s/constant $s/system $c/
cp -r $s/100/neutroRegion $s/100/uniform $c/100/
cat > $c/system/regionsDict <<'RD'
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      regionsDict;
}
regionSolvers
{
    Level_0
    {
        neutroRegion    pointKinetics;
    }
}
mappings
{
    neutroRegion
    {
    }
}
RD
sed -i -E 's/^(endTime\s+).*;/\1100.003;/; s/^(deltaT\s+).*;/\10.001;/; s/^(writeInterval\s+).*;/\11;/; s/^(adjustTimeStep\s+).*;/\1false;/' $c/system/controlDict
EOS

    printf '%s\n' "$1" >> Allrun_harness;
    echo '{ GeN-Foam -case $c 2>&1; echo $? > $c/log.exitGeN-Foam; } > $c/log.GeN-Foam' >> Allrun_harness;
    chmod +x Allrun_harness
}

_slab10 () 
{ 
    sed -i -E 's/^(endTime\s+).*;/\110;/; s/^(deltaT\s+).*;/\11;/; s/^(writeInterval\s+).*;/\110;/; s/^(adjustTimeStep\s+).*;/\1false;/' system/controlDict;
    grep -qE '^endTime\s+10;' system/controlDict || echo "_slab10: controlDict not patched" 1>&2
}

_slabDF () 
{ 
    sed -i -E "s/^(\s*neutroRegion\s+)diffusionNeutronics;/\1$1;/" system/regionsDict;
    sed -i -E 's/^(internalField\s+)uniform 1;/\1uniform 0;/' 0.orig/neutroRegion/defaultFlux2;
    sed -i -E "s/^(endTime\s+).*;/\1$2;/; s/^(deltaT\s+).*;/\11;/; s/^(writeInterval\s+).*;/\1$2;/; s/^(adjustTimeStep\s+).*;/\1false;/" system/controlDict;
    if [ -n "$5" ]; then
        sed -i -E 's/^(adjustDiscFactors\s+)false;/\1true;/' constant/neutroRegion/neutronicsProperties;
        grep -qE '^adjustDiscFactors\s+true;' constant/neutroRegion/neutronicsProperties || echo "_slabDF: adjustDiscFactors not patched" 1>&2;
    fi;
    python3 -I - "$3" "$4" "$5" <<'PYEOF'
import re, sys
fc, fr, ir = sys.argv[1:4]
p = 'constant/neutroRegion/nuclearData'; s = open(p).read()
def put(s, zone, key, v):
    i = s.index(zone); j = s.index(key, i); k = s.index(';', j)
    return s[:j] + key.ljust(16) + 'nonuniform List<scalar> 1 (%s)' % v + s[k:]
s = put(s, 'core', 'discFactor', fc)
s = put(s, 'reflector', 'discFactor', fr)
if ir:
    s = put(s, 'reflector', 'integralFlux', ir)
open(p, 'w').write(s)
p = 'system/neutroRegion/fvSolution'; s = open(p).read()
i = s.index('"flux.*'); j = s.index('{', i); k = s.index('}', j)
b = re.sub(r'(\n\s*tolerance\s+)[^;]*;', r'\g<1>1e-12;', s[j:k])
b = re.sub(r'(\n\s*relTol\s+)[^;]*;', r'\g<1>0;', b)
open(p, 'w').write(s[:j] + b + s[k:])
PYEOF

    grep -qE "^\s*neutroRegion\s+$1;" system/regionsDict || echo "_slabDF: regionsDict not patched" 1>&2;
    grep -q 'uniform 0;' 0.orig/neutroRegion/defaultFlux2 || echo "_slabDF: defaultFlux2 not patched" 1>&2;
    grep -qE "^endTime\s+$2;" system/controlDict || echo "_slabDF: controlDict not patched" 1>&2;
    grep -q "discFactor      nonuniform List<scalar> 1 ($4);" constant/neutroRegion/nuclearData || echo "_slabDF: nuclearData not patched" 1>&2
}

_slabNeg () 
{ 
    cat > Allrun_harness <<'EOS'
#!/bin/bash
cd ${0%/*} || exit 1
rm -rf 0; cp -r 0.orig 0
blockMesh -region neutroRegion > log.blockMesh 2>&1
{ GeN-Foam 2>&1; echo $? > log.exitGeN-Foam; } > log.GeN-Foam
exit 0
EOS

    chmod +x Allrun_harness
}

_slabPred () 
{ 
    sed -i -E "s/^(\s*neutroRegion\s+)diffusionNeutronics;/\1$1;/" system/regionsDict;
    if [ "$1" = SP3Neutronics ]; then
        sed -i -E 's/^(internalField\s+)uniform 1;/\1uniform 0;/' 0.orig/neutroRegion/defaultFlux2;
        grep -q 'uniform 0;' 0.orig/neutroRegion/defaultFlux2 || echo "_slabPred: defaultFlux2 not patched" 1>&2;
    fi;
    sed -i -E "s/^(endTime\s+).*;/\1$2;/; s/^(deltaT\s+).*;/\11;/; s/^(writeInterval\s+).*;/\1$2;/; s/^(adjustTimeStep\s+).*;/\1false;/" system/controlDict;
    grep -qE "^\s*neutroRegion\s+$1;" system/regionsDict || echo "_slabPred: regionsDict not patched" 1>&2;
    grep -qE "^endTime\s+$2;" system/controlDict || echo "_slabPred: controlDict not patched" 1>&2;
    printf '#!/bin/bash\ncd ${0%%/*} || exit 1\nSOLVER=%s; T=%s; CALLS=%s\n' "$1" "$2" "$3" > Allrun_harness;
    cat >> Allrun_harness <<'EOS'
rm -rf 0; cp -r 0.orig 0
blockMesh -region neutroRegion > log.blockMesh 2>&1
GeN-Foam > log.GeN-Foam 2>&1 || exit 1
sed -i -E 's/^(eigenvalueNeutronics\s+)true;/\1false;/' constant/neutroRegion/neutronicsProperties
grep -q 'eigenvalueNeutronics *false;' constant/neutroRegion/neutronicsProperties || exit 1
sed -i -E "s/^(endTime\s+).*;/\1$T.005;/; s/^(deltaT\s+).*;/\10.001;/; s/^(writeControl\s+).*;/\1timeStep;/; s/^(writeInterval\s+).*;/\11;/" system/controlDict
python3 -I - "$SOLVER" "$T" "$CALLS" <<'PYEOF' || exit 1
import re, sys
solver, T, calls = sys.argv[1], sys.argv[2], int(sys.argv[3])
p = 'system/neutroRegion/fvSolution'; s = open(p).read()
for key in ('"flux.*', '"prec.*'):
    i = s.index(key); j = s.index('{', i); k = s.index('}', j)
    b = re.sub(r'(\n\s*tolerance\s+)[^;]*;', r'\g<1>1e-14;', s[j:k])
    b = re.sub(r'(\n\s*relTol\s+)[^;]*;', r'\g<1>0;', b)
    s = s[:j] + b + s[k:]
s, n1 = re.subn(r'(\n\s*integralPredictor\s+)\w+;', r'\g<1>true;', s)
s, n2 = re.subn(r'(\n\s*neutronIterationResidual\s+)[^;]*;', r'\g<1>1e-10;', s)
s, n3 = re.subn(r'(\n\s*maxNeutronIterations\s+)[^;]*;', r'\g<1>300;', s)
assert n1 == n2 == n3 == 1, (n1, n2, n3)
open(p, 'w').write(s)
p = T + '/uniform/reactorState'; s = open(p).read()
m = re.search(r'\nkeff\s+([^;]+);', s)
s = s[:m.start()] + '\nkeff            %.17g;' % (float(m.group(1))*0.998) + s[m.end():]
open(p, 'w').write(s)
if calls > 1:
    p = 'system/regionsDict'; s = open(p).read()
    new = '''regionSolvers
{
    Level_0
    {
        Level_1     picardLoop;
    }
    Level_1
    {
        subSolvers
        {
            neutroRegion    %s;
        }
        maxResidual     1e-30;
        maxIterations   %s;
    }
}
''' % (solver, calls)
    s2 = re.sub(r'regionSolvers\s*\{\s*Level_0\s*\{[^{}]*\}\s*\}\s*', new, s, count=1)
    assert s2 != s, 'regionSolvers not found'
    open(p, 'w').write(s2)
PYEOF
GeN-Foam > log.GeN-Foam.transient 2>&1
EOS

    chmod +x Allrun_harness
}

_slabStep () 
{ 
    sed -i -E "s/^(\s*neutroRegion\s+)diffusionNeutronics;/\1$1;/" system/regionsDict;
    if [ "$1" = SP3Neutronics ]; then
        sed -i -E 's/^(internalField\s+)uniform 1;/\1uniform 0;/' 0.orig/neutroRegion/defaultFlux2;
        grep -q 'uniform 0;' 0.orig/neutroRegion/defaultFlux2 || echo "_slabStep: defaultFlux2 not patched" 1>&2;
    fi;
    sed -i -E "s/^(endTime\s+).*;/\1300;/; s/^(deltaT\s+).*;/\11;/; s/^(writeInterval\s+).*;/\1300;/; s/^(adjustTimeStep\s+).*;/\1false;/; s/^(writePrecision\s+).*;/\117;/" system/controlDict;
    grep -qE "^\s*neutroRegion\s+$1;" system/regionsDict || echo "_slabStep: regionsDict not patched" 1>&2;
    grep -qE "^endTime\s+300;" system/controlDict || echo "_slabStep: controlDict not patched" 1>&2;
    grep -qE "^writePrecision\s+17;" system/controlDict || echo "_slabStep: writePrecision not patched" 1>&2;
    python3 -I - "$5" "$6" <<'PYEOF'
import re, sys
fc, fr = sys.argv[1:3]
p = 'system/neutroRegion/fvSolution'; s = open(p).read()
for key in ('"flux.*', '"prec.*'):
    i = s.index(key); j = s.index('{', i); k = s.index('}', j)
    b = re.sub(r'(\n\s*tolerance\s+)[^;]*;', r'\g<1>1e-14;', s[j:k])
    b = re.sub(r'(\n\s*relTol\s+)[^;]*;', r'\g<1>0;', b)
    s = s[:j] + b + s[k:]
open(p, 'w').write(s)
if fc:
    p = 'constant/neutroRegion/nuclearData'; s = open(p).read()
    def put(s, zone, key, v):
        i = s.index(zone); j = s.index(key, i); k = s.index(';', j)
        return s[:j] + key.ljust(16) + 'nonuniform List<scalar> 1 (%s)' % v + s[k:]
    s = put(s, 'core', 'discFactor', fc)
    s = put(s, 'reflector', 'discFactor', fr)
    open(p, 'w').write(s)
PYEOF

    [ -z "$5" ] || grep -q "discFactor      nonuniform List<scalar> 1 ($6);" constant/neutroRegion/nuclearData || echo "_slabStep: nuclearData not patched" 1>&2;
    printf '#!/bin/bash\ncd ${0%%/*} || exit 1\nF=%s; RES=%s; MAXIT=%s\n' "$2" "$3" "$4" > Allrun_harness;
    cat >> Allrun_harness <<'EOS'
rm -rf 0; cp -r 0.orig 0
blockMesh -region neutroRegion > log.blockMesh 2>&1
GeN-Foam > log.GeN-Foam 2>&1 || exit 1
sed -i -E 's/^(eigenvalueNeutronics\s+)true;/\1false;/' constant/neutroRegion/neutronicsProperties
grep -q 'eigenvalueNeutronics *false;' constant/neutroRegion/neutronicsProperties || exit 1
sed -i -E "s/^(endTime\s+).*;/\1300.01;/; s/^(deltaT\s+).*;/\10.001;/; s/^(writeControl\s+).*;/\1timeStep;/; s/^(writeInterval\s+).*;/\11;/" system/controlDict
python3 -I - "$F" "$RES" "$MAXIT" <<'PYEOF' || exit 1
import re, sys
f, res, maxit = float(sys.argv[1]), sys.argv[2], sys.argv[3]
beta = 0.0028835655
p = 'system/neutroRegion/fvSolution'; s = open(p).read()
for k, v in (('integralPredictor', 'false'), ('implicitPredictor', 'false'),
             ('aitkenAcceleration', 'false'), ('neutronIterationResidual', res),
             ('maxNeutronIterations', maxit)):
    s, n = re.subn(r'(\n\s*%s\s+)[^;]*;' % k, r'\g<1>%s;' % v, s)
    assert n == 1, k
open(p, 'w').write(s)
p = '300/uniform/reactorState'; s = open(p).read()
m = re.search(r'\nkeff\s+([^;]+);', s)
s = s[:m.start()] + '\nkeff            %.17g;' % (float(m.group(1))*(1 - f*beta)) + s[m.end():]
open(p, 'w').write(s)
PYEOF
GeN-Foam > log.GeN-Foam.transient 2>&1
EOS

    chmod +x Allrun_harness
}

_slabVoid () 
{ 
    sed -i -E 's/^(adjustTimeStep\s+).*;/\1false;/; s/^(deltaT\s+).*;/\10.001;/; s/^(endTime\s+).*;/\10.002;/; s/^(writeControl\s+).*;/\1timeStep;/; s/^(writeInterval\s+).*;/\110;/' system/controlDict;
    sed -i -E 's/^(\s*neutroRegion\s+)diffusionNeutronics;/\1SP3Neutronics;/' system/regionsDict;
    sed -i -E 's/^(\s*eigenvalueNeutronics\s+)true;/\1false;/' constant/neutroRegion/neutronicsProperties;
    sed -i -E "s/^(\s*integralPredictor\s+)false;/\1$1;/" system/neutroRegion/fvSolution;
    python3 -I - <<'PYEOF'
import re
f = 'constant/neutroRegion/nuclearData'; t = open(f).read()
i = t.index('reflector'); r = t[i:]
r, n1 = re.subn(r'sigmaRemoval\s+nonuniform List<scalar> 1 \(3\);', 'sigmaRemoval    nonuniform List<scalar> 1 (0);', r, count=1)
r, n2 = re.subn(r'scatteringMatrixP0 1 1 \( \( 0\.1 \) \);', 'scatteringMatrixP0 1 1 ( ( 0 ) );', r, count=1)
assert n1 == n2 == 1, (n1, n2)
open(f, 'w').write(t[:i] + r)
PYEOF

    grep -qE '^endTime\s+0.002;' system/controlDict || echo "_slabVoid: controlDict not patched" 1>&2;
    grep -qE '^\s*neutroRegion\s+SP3Neutronics;' system/regionsDict || echo "_slabVoid: regionsDict not patched" 1>&2;
    grep -qE '^\s*eigenvalueNeutronics\s+false;' constant/neutroRegion/neutronicsProperties || echo "_slabVoid: neutronicsProperties not patched" 1>&2;
    grep -qE "^\s*integralPredictor\s+$1;" system/neutroRegion/fvSolution || echo "_slabVoid: fvSolution not patched" 1>&2;
    cat > Allrun_harness <<'EOS'
#!/bin/bash
cd ${0%/*} || exit 1
rm -rf 0; cp -r 0.orig 0
blockMesh -region neutroRegion > log.blockMesh 2>&1
{ GeN-Foam 2>&1; echo $? > log.exitGeN-Foam; } > log.GeN-Foam
exit 0
EOS

    chmod +x Allrun_harness
}

_smallEsfrSolver () 
{ 
    patch_smallEsfr;
    sed -i -E "s/^(\s*neutroRegion\s+)diffusionNeutronics;/\1$1;/" system/regionsDict;
    grep -q "neutroRegion *$1;" system/regionsDict || echo "smallEsfr variant: regionsDict not patched" 1>&2
}

_smallEsfrTransient () 
{ 
    _smallEsfrSolver $1;
    foamDictionary system/controlDict -entry endTime -set 5 > /dev/null;
    cat > Allrun_harness <<'EOF'
#!/bin/bash
cd ${0%/*} || exit 1
./Allrun_parallel || exit 1
foamDictionary constant/neutroRegion/neutronicsProperties -entry eigenvalueNeutronics -set false
foamDictionary system/controlDict -entry startFrom -set latestTime
foamDictionary system/controlDict -entry endTime -set 5.05
foamDictionary system/controlDict -entry deltaT -set 0.01
mv log.GeN-Foam log.GeN-Foam.eigenvalue
mpirun -np 4 GeN-Foam -parallel > log.GeN-Foam 2>&1
EOF

    chmod +x Allrun_harness
}

_xsLaw () 
{ 
    _xsgen nd constant/neutroRegion/nuclearData '{"vars": [["TFuel", "'$1'"]], "zones": {"core": {}, "reflector": {}}, "states": [{"name": "reference", "values": {"TFuel": 900.0}, "zones": ["core", "reflector"]}, {"name": "s1", "values": {"TFuel": '$2'}, "zones": {"core": {"nuSigmaEff": 5.6}}}]}';
    _xsgen field 0.orig/neutroRegion/TFuel TFuel '[0 0 0 1 0 0 0]' 1000
}

_xsOvl () 
{ 
    _xsSlab 3;
    _xsnp isWriteXS true;
    sed -i -E 's/^(writeInterval\s+).*;/\11;/' system/controlDict;
    local zl='["reflector", "core", "ovl"]';
    [ $1 = before ] && zl='["reflector", "ovl", "core"]';
    _xsgen nd constant/neutroRegion/nuclearData '{"vars": [["TFuel", "lin"]], "zones": {"reflector": {}, "core": {}, "ovl": {"like": "core", "D": 0.3, "nuSigmaEff": 5.0}}, "states": [{"name": "reference", "values": {"TFuel": 900.0}, "zones": '"$zl"'}, {"name": "s1", "values": {"TFuel": 1200.0}, "zones": {"core": {"D": 0.13}}}]}';
    _xsgen field 0.orig/neutroRegion/TFuel TFuel '[0 0 0 1 0 0 0]' 1200;
    cat > system/neutroRegion/topoSetDict <<'EOD'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name ovlSet; type cellSet; action new; source boxToCell; box (-1 -1 -0.1) (1 1 0.1); }
    { name ovl; type cellZoneSet; action new; source setToCellZone; set ovlSet; }
);
EOD

    sed -i 's|^blockMesh -region neutroRegion > log.blockMesh 2>&1$|blockMesh -region neutroRegion > log.blockMesh 2>\&1\ntopoSet -region neutroRegion > log.topoSet 2>\&1|' Allrun_harness
    grep -q '^topoSet' Allrun_harness || echo "_xsOvl: Allrun_harness not patched" 1>&2;
    grep -qE '^writeInterval\s+1;' system/controlDict || echo "_xsOvl: controlDict not patched" 1>&2
}

_xsRod () 
{ 
    _xsSlab 5 ${5:-1};
    _xsnp isWriteXS true;
    sed -i -E 's/^(writeInterval\s+).*;/\11;/' system/controlDict;
    sed -i '/^\/\/ \*\*\*\*/d' system/controlDict;
    cat >> system/controlDict <<'EOC'
functions
{
    xsOut
    {
        type            writeObjects;
        libs            (utilityFunctionObjects);
        region          neutroRegion;
        objects         (IV0 Beta0 lambda0 BetaTot fuelFraction secondaryPowerVolumeFraction
                         fractionToSecondaryPower discFactor0);
        writeOption     anyWrite;
        writeControl    writeTime;
    }
}
EOC

    _xsgen nd constant/neutroRegion/nuclearData "{\"vars\": [], $XSROD_ZONES, $XSROD_STATES}"
    _xsgen mesh system/neutroRegion/blockMeshDict "{\"axis\": \"$1\", $XSROD_MESH}";
    local et=${4:+"\"endTime\": \"$4\", "};
    _xsgen crmove constant/neutroRegion/CRmove "{\"rod\": {\"startTime\": \"$3\", ${et}\"speed\": \"0.02\", \"initialDistanceFromMeshCR\": \"0\", \"followerName\": \"$2\"}}";
    rm -rf constant/neutroRegion/polyMesh;
    [ $1 = x ] && _xsnp axialOrientation '(1 0 0)';
    true
}

_xsSlab () 
{ 
    _slabDF diffusionNeutronics $1 1 1;
    local np=${2:-1};
    cat > Allrun_harness <<EOS
#!/bin/bash
cd \${0%/*} || exit 1
rm -rf 0 processor*; cp -r 0.orig 0
blockMesh -region neutroRegion > log.blockMesh 2>&1
if [ $np -gt 1 ]; then
    foamDictionary system/neutroRegion/decomposeParDict -entry numberOfSubdomains -set $np > /dev/null 2>&1
    foamDictionary system/neutroRegion/decomposeParDict -entry simpleCoeffs/n -set "(1 1 $np)" > /dev/null 2>&1
    decomposePar -region neutroRegion > log.decomposePar 2>&1
    { mpirun -np $np GeN-Foam -parallel 2>&1; echo \$? > log.exitGeN-Foam; } > log.GeN-Foam
    reconstructPar -region neutroRegion > log.reconstructPar 2>&1
else
    { GeN-Foam 2>&1; echo \$? > log.exitGeN-Foam; } > log.GeN-Foam
fi
exit 0
EOS

    chmod +x Allrun_harness
}

_xsgen () 
{ 
    python3 -I ../../../common/xsgen.py "$@"
}

_xsnp () 
{ 
    python3 -I - "$1" "$2" <<'PYEOF'
import re, sys
k, v = sys.argv[1:3]
p = 'constant/neutroRegion/neutronicsProperties'; s = open(p).read()
pat = re.compile(r'^(\s*%s\s+)[^;]*;' % re.escape(k), re.M)
if pat.search(s):
    s = pat.sub(lambda m: m.group(1) + v + ';', s, count=1)
else:
    s = s.rstrip() + '\n\n%s %s;\n' % (k, v)
open(p, 'w').write(s)
PYEOF

    grep -qE "^\s*$1\s+$(printf '%s' "$2" | sed 's/[][()\.*^$]/\\&/g');" constant/neutroRegion/neutronicsProperties || echo "_xsnp: $1 not set" 1>&2
}

patch_fftf () 
{ 
    sed -i -E 's/^endTimeSS=900$/endTimeSS=20/; s/^endTimeT=1200$/endTimeT=22/' Allrun_parallel;
    grep -q '^endTimeSS=20$' Allrun_parallel || echo "patch_fftf: Allrun_parallel not patched" 1>&2
}

patch_fftfDiff () 
{ 
    sed -i -E 's/^endTimeSS_N=.*/endTimeSS_N=10/; s/^cases=.*/cases="steadyStateN"/' Allrun_powerFromDiffusion;
    grep -q '^cases="steadyStateN"' Allrun_powerFromDiffusion || echo "fftfDiff: not patched" 1>&2;
    python3 - <<'PYEOF'
p = 'dictionaries/steadyStates_powerFromDiffusion/regionsDict_steadyStateN'
s = open(p).read()
assert 'regionSolvers' not in s
s = s.replace('mappings\n', 'regionSolvers\n{\n    Level_0\n    {\n        neutroRegion    diffusionNeutronics;\n    }\n}\n\nmappings\n', 1)
assert 'regionSolvers' in s
open(p, 'w').write(s)
# the 24-group nuclearData declares five xsVariables but its single state
# (reference) gives no value for them, which the current XS format requires:
# empty xsVariables in the copy, each zone keeps its reference cross sections
# (a test of the 24-group code paths, not of FFTF physics)
import re
p = 'rootCase/constant/neutroRegion/nuclearData'
s = open(p).read()
s, n = re.subn(r'\nxsVariables\s*\{[^}]*\}', '\nxsVariables\n{\n}', s, count=1)
assert n == 1
open(p, 'w').write(s)
PYEOF

}

patch_fftfGEM () 
{ 
    patch_fftf;
    f=rootCase/constant/neutroRegion/nuclearData;
    if grep -q '^reactivityFeedback' $f; then
        python3 ../../../common/blockset.py $f GEM sodiumLevelRef 2.316 && python3 ../../../common/blockset.py $f TCool coefficient -2.0E-06 || echo "fftfGEM: nuclearData not patched" 1>&2;
        return;
    fi;
    sed -i -E 's/^(GEMSodiumLevelRef\s+)2\.216;/\12.316;/; s/^(feedbackCoeffTCool\s+)0;/\1-2.0E-06;/' $f;
    grep -q '^GEMSodiumLevelRef   2.316;' $f && grep -q '^feedbackCoeffTCool          -2.0E-06;' $f || echo "fftfGEM: nuclearData not patched" 1>&2
}

patch_godivaSN2Dy () 
{ 
    _godivaBoxEmpty 20 1 20 y;
    _godivaTight 60;
    blockMesh -region neutroRegion > log.blockMesh 2>&1;
    grep -qE 'type\s+empty;' constant/neutroRegion/polyMesh/boundary || echo "godivaSN2Dy: not patched" 1>&2
}

patch_godivaSNbox () 
{ 
    _godivaBox;
    foamDictionary system/controlDict -entry endTime -set 2 > /dev/null;
    foamDictionary system/controlDict -entry writeInterval -set 2 > /dev/null;
    sed -i -E 's/^(isLowMemory\s+)true;/\1false;/' constant/neutroRegion/neutronicsProperties;
    grep -qE '^isLowMemory\s+false;' constant/neutroRegion/neutronicsProperties || echo "godivaSNbox: not patched" 1>&2;
    blockMesh -region neutroRegion > log.blockMesh 2>&1
}

patch_msfr () 
{ 
    sed -i -E 's/^endTimeTH=15$/endTimeTH=1/; s/^endTimeEN=165$/endTimeEN=6/; s/^endTimeTransient=175$/endTimeTransient=7/' Allrun;
    sed -i -E 's/(-entry writeInterval -set )50(\s*)$/\15\2/; s/(-entry writeInterval -set )10(\s*)$/\11\2/' Allrun;
    grep -q '^endTimeEN=6$' Allrun || echo "patch_msfr: Allrun not patched" 1>&2;
    grep -q 'writeInterval -set 5' Allrun || echo "patch_msfr: writeInterval not patched" 1>&2
}

patch_msfrAdjoint () 
{ 
    _msfrSolver adjointDiffusionNeutronics;
    sed -i -E 's/^all_cases=.*/all_cases="steadyStateTH steadyStateEN"/' Allrun;
    sed -E "s/^(\s*object\s+)defaultFlux;/\1adjointDefaultFlux;/" rootCase/0/neutroRegion/defaultFlux > rootCase/0/neutroRegion/adjointDefaultFlux;
    _msfrAdjointSolvers;
    sed -i -E '/setSteadyStateEN\(\)/,/^\}/ s/(-entry PIMPLE\/solveEnergy -set )true/\1false/' Allrun
}

patch_msfrSN () 
{ 
    _msfrSolver SNNeutronics;
    sed -i -E 's/^all_cases=.*/all_cases="steadyStateTH steadyStateEN"/' Allrun;
    cp ../../../../../tutorials/reactorCases/3D_SmallESFR/constant/neutroRegion/quadratureSet rootCase/constant/neutroRegion/;
    _addSolverAt rootCase/system/neutroRegion/fvSolution 'angularFlux.*' '        solver PBiCGStab;\n        preconditioner DILU;\n        tolerance 1e-7;\n        relTol 1e-1;\n';
    python3 - <<'PYEOF'
import re
for f in ('rootCase/0/neutroRegion/defaultFlux', 'rootCase/0/neutroRegion/defaultFlux2'):
    try:
        s = open(f).read()
    except OSError:
        continue
    s = re.sub(r'\{[^{}]*type\s+albedoSP3;[^{}]*\}',
               '{\n        type            inletOutlet;\n        phi             facePhi;\n'
               '        inletValue      uniform 0;\n        value           uniform 0;\n    }', s)
    open(f, 'w').write(s)
PYEOF

}

patch_msfrSP3solid () 
{ 
    _msfrSolid SP3Neutronics
}

patch_msfrSP3solidPred () 
{ 
    patch_msfrSP3solid;
    f=rootCase/system/neutroRegion/fvSolution;
    sed -i -E 's/^(\s*integralPredictor\s+)false;/\1true;/; s/^(\s*implicitPredictor\s+)false;/\1true;/' $f;
    grep -c 'Predictor *true;' $f | grep -q 2 || echo "msfrSP3solidPred: predictors not patched" 1>&2;
    _msfrTransient10ms
}

patch_msfrSS () 
{ 
    patch_msfr;
    sed -i -E 's/^all_cases=.*/all_cases="steadyStateTH steadyStateEN"/' Allrun
}

patch_msrPKshift () 
{ 
    _msrStageHead;
    cat >> Allrun_harness <<'EOS'
sed -i -E 's/^(endTime\s+).*;/\1100.2;/; s/^(deltaT\s+).*;/\10.01;/; s/^(writeInterval\s+).*;/\120;/' $c/system/controlDict
for r in fluidRegion:simple neutroRegion:manual; do
cat > $c/system/${r%:*}/decomposeParDict <<DD
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 4;
method ${r#*:};
simpleCoeffs { n (1 1 4); delta 0.001; }
manualCoeffs { dataFile "cellDecomposition"; }
DD
done
cp $c/system/fluidRegion/decomposeParDict $c/system/decomposeParDict
python3 -I - $c/constant/neutroRegion/cellDecomposition <<'PYEOF'
import sys
labels = [(i//160 + 1) % 4 for i in range(640)]
s = 'FoamFile { version 2.0; format ascii; class labelList; object cellDecomposition; }\n'
s += '%d\n(\n%s\n)\n' % (len(labels), '\n'.join(str(l) for l in labels))
open(sys.argv[1], 'w').write(s)
PYEOF
decomposePar -region fluidRegion -copyUniform -force -case $c > $c/log.decomposePar 2>&1
decomposePar -region neutroRegion -copyUniform -case $c >> $c/log.decomposePar 2>&1
for p in $c/processor*; do mkdir -p $p/100/uniform; cp $c/100/uniform/reactorState $p/100/uniform/; done
EOS

    _msrStageRun 'mpirun -np 4 GeN-Foam -parallel -case $c'
}

patch_pkCouplingTerms () 
{ 
    for f in dictionaries/transient/nuclearData_noBoron dictionaries/transient/nuclearData_withBoron;
    do
        if grep -q '^reactivityFeedback' $f; then
            for tv in TClad:-1e-06 TCool:-2e-06 rhoCool:1e-05 TStruct:-1.5e-06 TStructMech:-5e-07;
            do
                python3 ../../../common/blockset.py $f ${tv%%:*} coefficient ${tv#*:} || echo "pkCouplingTerms: $f $tv not patched" 1>&2;
            done;
            continue;
        fi;
        sed -i -E 's/^(feedbackCoeffTClad\s+)0;/\1-1e-06;/; s/^(feedbackCoeffTCool\s+)0;/\1-2e-06;/;
                   s/^(feedbackCoeffRhoCool\s+)0;/\11e-05;/; s/^(feedbackCoeffTStruct\s+)0;/\1-1.5e-06;/;
                   s/^(feedbackCoeffTStructMech\s+)0;/\1-5e-07;/' $f;
        [ $(grep -cE '^feedbackCoeff(TClad|TCool|RhoCool|TStruct|TStructMech) +-?[1-9]' $f) = 5 ] || echo "pkCouplingTerms: $f not patched" 1>&2;
    done
}

patch_pkPowerFields () 
{ 
    for f in dictionaries/transient/nuclearData_noBoron dictionaries/transient/nuclearData_withBoron;
    do
        printf '\nupdatePowerFields\n{\n    fluidRegion     cellPowerDensityStructure;\n}\n' >> $f;
    done;
    # A field of updatePowerFields must not also be mapped: the transients
    # rescale the fluid power read from the steady state instead of mapping
    # it from the neutronics
    python3 -I - dictionaries/transient/regionsDict <<'PYEOF'
import re, sys
p = sys.argv[1]
s = open(p).read()
s, n = re.subn(r'\n    fluidRegion\n    \{\n        neutroRegion\n        \{[^}]*\}\n    \}', '\n    fluidRegion\n    {\n    }', s)
print('' if n == 1 else 'pkPowerFields: regionsDict not patched')
open(p, 'w').write(s)
PYEOF
}

patch_pkPowerFieldsList () 
{ 
    patch_pkPowerFields;
    sed -i -E 's/^cases=.*/cases="steadyState transientNoDriveline"/' Allrun;
    sed -i -E '/setTransientNoDriveline\(\)/,/^\}/ s/(-entry endTime -set )200$/\1100/' Allrun;
    grep -q '^cases="steadyState transientNoDriveline"$' Allrun || echo "pkPowerFieldsList: cases not patched" 1>&2;
    awk '/setTransientNoDriveline\(\)/,/^\}/' Allrun | grep -q 'endTime -set 100$' || echo "pkPowerFieldsList: endTime not patched" 1>&2;
    cat > Allrun_harness <<'EOS'
#!/bin/bash
cd ${0%/*} || exit 1
./Allrun || exit 1
s=transientNoDriveline
c=listStage
rm -rf $c; mkdir -p $c
cp -r $s/constant $s/system $s/100 $c/
sed -i -E 's/^(endTime\s+).*;/\1100.003;/; s/^(deltaT\s+).*;/\10.001;/; s/^(writeInterval\s+).*;/\11;/; s/^(adjustTimeStep\s+).*;/\1false;/; s/^(writeControl\s+).*;/\1timeStep;/' $c/system/controlDict
python3 -I - $c '(cellPowerDensityStructure cellPowerDensityLiquid)' <<'PYEOF'
import re, sys
d, entry = sys.argv[1], sys.argv[2]
p = d + '/system/regionsDict'
s = open(p).read()
s, n = re.subn(r'\n    fluidRegion\n    \{\n        neutroRegion\n        \{[^}]*\}\n    \}', '\n    fluidRegion\n    {\n    }', s)
assert n <= 1, 'mapping'  # 0: already removed by patch_pkPowerFields
open(p, 'w').write(s)
p = d + '/constant/neutroRegion/nuclearData'
s = open(p).read()
s, n = re.subn(r'\nupdatePowerFields\n\{[^}]*\}\n', '\nupdatePowerFields\n{\n    fluidRegion     %s;\n}\n' % entry, s)
assert n == 1, 'updatePowerFields'
open(p, 'w').write(s)
q = d + '/100/fluidRegion/cellPowerDensityLiquid'
t = open(q).read()
t, n = re.subn(r'internalField\s+[^;]*;', 'internalField   uniform 1e5;', t, count=1)
assert n == 1, 'cellPowerDensityLiquid'
open(q, 'w').write(t)
s = open(p).read()
s, n = re.subn(r'(externalReactivityTimeProfile\s*\{.*?table\s*\()(.*?)(\)\s*;)', r'\1 (0 0.0001) \3', s, flags=re.S)
assert n == 1, 'profile'
open(p, 'w').write(s)
PYEOF
{ GeN-Foam -case $c 2>&1; echo $? > $c/log.exitGeN-Foam; } > $c/log.GeN-Foam
exit $(cat $c/log.exitGeN-Foam)
EOS

    chmod +x Allrun_harness
}

patch_slabRadExpOblique () 
{ 
    _xsSlab 2;
    _xsnp isWriteXS true;
    _xsnp axialOrientation '(1 1 0)';
    sed -i -E 's/^(writeInterval\s+).*;/\11;/' system/controlDict;
    sed -i '/^\/\/ \*\*\*\*/d' system/controlDict;
    cat >> system/controlDict <<'EOC'
functions
{
    radExpOut
    {
        type            writeObjects;
        libs            (utilityFunctionObjects);
        region          neutroRegion;
        objects         (radExp);
        writeOption     anyWrite;
        writeControl    writeTime;
    }
}
EOC

    _xsgen mesh system/neutroRegion/blockMeshDict '{"axis": "x", "blocks": [["reflector", -1.0, -0.5, 50], ["core", -0.5, 0.5, 100], ["reflector", 0.5, 1.0, 50]]}'
    rm -rf constant/neutroRegion/polyMesh;
    _xsgen nd constant/neutroRegion/nuclearData '{"vars": [["radExp", "lin"]], "zones": {"core": {}, "reflector": {}}, "states": [{"name": "reference", "values": {"radExp": 0.0}, "zones": ["core", "reflector"]}, {"name": "s1", "values": {"radExp": 0.01}, "zones": {"core": {"nuSigmaEff": 5.6}, "reflector": {"D": 0.25}}}]}';
    python3 -I - <<'PYEOF'
a, b, c = 0.02, 0.004, 0.01
xs = [-1.0 + (i + 0.5)*0.01 for i in range(200)]
s = ['FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       volVectorField;'
     '\n    object      disp;\n}\n', 'dimensions      [0 1 0 0 0 0 0];\n',
     'internalField   nonuniform List<vector> %d\n(' % len(xs)]
s += ['(%r %r %r)' % (a*x, b*x, c*x) for x in xs]
s += [');\n', 'boundaryField\n{\n    walls\n    {\n        type            zeroGradient;\n    }'
      '\n    "(top|bottom)"\n    {\n        type            zeroGradient;\n    }\n}\n']
open('0.orig/neutroRegion/disp', 'w').write('\n'.join(s))
PYEOF

    grep -q 'radExpOut' system/controlDict || echo "slabRadExpOblique: controlDict not patched" 1>&2;
    grep -qE '^\s*radExp lin;' constant/neutroRegion/nuclearData || echo "slabRadExpOblique: nuclearData not written" 1>&2
}

patch_smallEsfr () 
{ 
    foamDictionary system/controlDict -entry endTime -set 10 > /dev/null 2>&1;
    foamDictionary system/controlDict -entry writeInterval -set 5 > /dev/null 2>&1;
    sed -i -E '/"(CRDisp|fuelDisp)"/,/\}/ s/^(\s*solver\s+)PBiCG;/\1PBiCGStab;/' system/thermoMechanicalRegion/fvSolution;
    grep -cE '^\s*solver\s+PBiCGStab;' system/thermoMechanicalRegion/fvSolution | grep -qx 2 || echo "patch_smallEsfr: solver not patched" 1>&2
}

patch_smallEsfrSN () 
{ 
    _smallEsfrSolver SNNeutronics;
    _addNeutroSolver 'angularFlux.*' '        solver PBiCGStab;\n        preconditioner DILU;\n        tolerance 1e-7;\n        relTol 1e-1;\n'
}

patch_smallEsfrSP3 () 
{ 
    _smallEsfrSolver SP3Neutronics
}


#------------------------------------------------------------------------------
# Thermal-hydraulics (tests/regression/thermalHydraulics). Most cases edit
# featureCases/1D_HX/onePhase: two channels of 60 cells (primary pPipe,
# heater, pHX; secondary sPipe, sHX) joined by a heat exchanger, onePhase
#------------------------------------------------------------------------------

# Sets an entry with foamDictionary: file, entry, value (a number is
# written with 6 significant digits)
_thSet ()
{
    foamDictionary "$1" -entry "$2" -set "$3" > /dev/null 2>&1 \
        || echo "_thSet: $1 $2 not patched" 1>&2
}

# Allrun_th: blockMesh of fluidRegion when the copy has no mesh, then
# GeN-Foam (log.GeN-Foam, exit status in log.exitGeN-Foam)
_thAllrun ()
{
    cat > Allrun_th <<'SHEOF'
#!/bin/bash
cd ${0%/*} || exit 1
if [ ! -d constant/fluidRegion/polyMesh ]
then
    blockMesh -region fluidRegion > log.blockMesh 2>&1 || exit 1
fi
{ GeN-Foam 2>&1; echo $? > log.exitGeN-Foam; } > log.GeN-Foam
[ "$(cat log.exitGeN-Foam)" = 0 ] || exit 1
SHEOF
    chmod +x Allrun_th
}

# Adds to Allrun_th a restart from the latest time to the end time $1
# (log.GeN-Foam.restart)
_thAllrunRestart ()
{
    cat >> Allrun_th <<SHEOF
foamDictionary system/controlDict -entry startFrom -set latestTime > /dev/null || exit 1
foamDictionary system/controlDict -entry endTime -set $1 > /dev/null || exit 1
{ GeN-Foam 2>&1; echo \$? > log.exitGeN-Foam; } > log.GeN-Foam.restart
[ "\$(cat log.exitGeN-Foam)" = 0 ] || exit 1
SHEOF
}

# 1D_HX to the end time $1, written every $2 s, run by Allrun_th; the
# surfaceFieldValue functions of the tutorial removed
_hxShort ()
{
    _thSet system/controlDict endTime $1
    _thSet system/controlDict writeInterval $2
    foamDictionary system/controlDict -entry functions -remove > /dev/null 2>&1
    _thAllrun
}

# Edits a file with Python: file, then statements that change the text t of
# the file (module re available); "not patched" if the text does not change
_thEdit ()
{
    python3 -I - "$1" "$2" <<'PYEOF'
import re, sys
path, body = sys.argv[1], sys.argv[2]
s = open(path).read()
scope = {'re': re, 't': s}
exec(body, scope)
new = scope['t']
if new == s:
    print(f'_thEdit: {path} not patched')
else:
    open(path, 'w').write(new)
PYEOF
}

# Closed column: the primary channel of 1D_HX alone (pPipe, heater, pHX,
# pPipe, 3 m along z, gravity -z), every face a wall, fluid at rest, heater
# power density 1e8 W/m3, no heat exchanger; pRefCell 0 (the bottom cell,
# where p is largest)
_hxBox ()
{
    cat > system/fluidRegion/blockMeshDict <<'EOB'
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      blockMeshDict;
}

scale   0.1;

vertices
(
    (0 0 0) (1 0 0) (1 1 0) (0 1 0)
    (0 0 5) (1 0 5) (1 1 5) (0 1 5)
    (0 0 15) (1 0 15) (1 1 15) (0 1 15)
    (0 0 25) (1 0 25) (1 1 25) (0 1 25)
    (0 0 30) (1 0 30) (1 1 30) (0 1 30)
);

blocks
(
    hex ( 0 1 2 3 4 5 6 7 ) pPipe (1 1 10) simpleGrading (1 1 1)
    hex ( 4 5 6 7 8 9 10 11 ) heater (1 1 20) simpleGrading (1 1 1)
    hex ( 8 9 10 11 12 13 14 15 ) pHX (1 1 20) simpleGrading (1 1 1)
    hex ( 12 13 14 15 16 17 18 19 ) pPipe (1 1 10) simpleGrading (1 1 1)
);

boundary
(
);

defaultPatch
{
    name walls;
    type wall;
}
EOB
    rm -rf constant/fluidRegion/polyMesh
    python3 -I - <<'PYEOF'
for f, wall in (('U', 'type slip;'), ('T', 'type zeroGradient;'),
                ('p_rgh', 'type fixedFluxPressure; value $internalField;')):
    p = '0/fluidRegion/' + f
    s = open(p).read()
    i = s.index('boundaryField'); j = s.rindex('}')
    s = s[:i] + 'boundaryField\n{\n    walls\n    {\n        %s\n    }\n' % wall + s[j:]
    if f == 'U':
        s = s.replace('uniform (0 0 2);', 'uniform (0 0 0);')
    open(p, 'w').write(s)
p = 'constant/fluidRegion/phaseProperties'
s = open(p).read()
i = s.index('    heatExchangers'); j = s.index('regimeMapModels')
s = s[:i] + '}\n\n' + s[j:]
for a, b in (('"pPipe:sPipe:pHX:sHX"', '"pPipe:pHX"'),
             ('"pPipe:sPipe:pHX:sHX:heater"', '"pPipe:pHX:heater"'),
             ('"heater:pHX:sHX"', '"heater"'),
             ('powerDensity    1.1e9;', 'powerDensity    1e8;')):
    if a not in s:
        print('_hxBox: phaseProperties not patched: ' + a)
    s = s.replace(a, b)
open(p, 'w').write(s)
PYEOF
    _thSet system/fluidRegion/fvSolution PIMPLE/pRefCell 0
}

# Compressible fluid: perfectFluid equation of state (rho = rho0 + p/(R T),
# psi = 1/(R T) about 1e-7 s2/m2), constant properties; energy $1 (h:
# sensibleEnthalpy with hConst, e: sensibleInternalEnergy with eConst)
_thCompressible ()
{
    local thermo=hConst energy=sensibleEnthalpy cp=Cp
    if [ "$1" = e ]
    then
        thermo=eConst; energy=sensibleInternalEnergy; cp=Cv
    fi
    local p=constant/fluidRegion/thermophysicalProperties
    sed -i '/^thermoType/,$d' $p
    cat >> $p <<EOT
thermoType
{
    type            heRhoThermo;
    mixture         pureMixture;
    transport       const;
    thermo          $thermo;
    equationOfState perfectFluid;
    specie          specie;
    energy          $energy;
}

pRef            1e5;

mixture
{
    specie
    {
        molWeight       22.989769;
    }
    equationOfState
    {
        R               15300;
        rho0            850;
    }
    thermodynamics
    {
        $cp              1250;
        Hf              0;
    }
    transport
    {
        mu              2.5e-4;
        Pr              0.005;
    }
}
EOT
}

# Function object that writes to the log the fluid mass of fluidRegion (the
# integral of the density weighted with the fluid fraction alpha)
_thFluidMass ()
{
    cat >> system/controlDict <<'EOT'

functions
{
    fluidMass
    {
        type            volFieldValue;
        libs            (fieldFunctionObjects);
        region          fluidRegion;
        log             true;
        writeFields     false;
        operation       weightedVolIntegrate;
        weightField     alpha;
        fields          (thermo:rho);
    }
}
EOT
}

# The channel of the verification case thermalHydraulics/correlations: ten
# cells along x, each a zone with its own Dh and structure volume fraction
# (0 to 0.6), Reynolds number from 4 to 2e5, flow and pressure only, ten time
# steps of 1e4 s to a steady flow; drag and heat-transfer models from
# models/$1, run by Allrun_th
_corrChannel ()
{
    rm -rf run log.Allrun
    cp -r case/constant case/system . || echo "_corrChannel: case not copied"
    rm -rf 0 && cp -r case/0.orig 0
    cp models/$1 constant/fluidRegion/models || echo "_corrChannel: models/$1 not patched"
    _thAllrun
}

#------------------------------------------------------------------------------
# Pipe junctions (tests/regression/thermalHydraulics/junction*): copies of
# featureCases/1D_pipingNetwork (onePhase in region fluid, pipes joined by
# discontinuousCyclicAMI patch pairs)
#------------------------------------------------------------------------------

# Allrun_th for region fluid: blockMesh when the copy has no mesh, then
# GeN-Foam (log.GeN-Foam, exit status in log.exitGeN-Foam)
_pipeAllrun ()
{
    cat > Allrun_th <<'SHEOF'
#!/bin/bash
cd ${0%/*} || exit 1
if [ ! -d constant/fluid/polyMesh ]
then
    blockMesh -region fluid > log.blockMesh 2>&1 || exit 1
fi
{ GeN-Foam 2>&1; echo $? > log.exitGeN-Foam; } > log.GeN-Foam
[ "$(cat log.exitGeN-Foam)" = 0 ] || exit 1
SHEOF
    chmod +x Allrun_th
}

# Two straight pipes along x of 1 m and 10 cells each, square section of
# 0.1 m (area 0.01 m2): pipe1 from x = 0 (patch inlet) to 1, pipe2 from 1 to
# 2 (patch outlet), side faces in the wall patch pipeWall, joined at x = 1
# by the discontinuousCyclicAMI pair pipe1_outletAMI (owner) and
# pipe2_inletAMI (coincident faces, transform noOrdering); no mesh, 0/fluid/V
# and functions of the tutorial. Optional arguments: the cells across the
# section of pipe1 and of pipe2 in y and z (default 1), so that the
# junction patches have n1 x n1 and n2 x n2 faces
_pipes2 ()
{
    local n1=${1:-1} n2=${2:-${1:-1}}
    rm -rf constant/fluid/polyMesh 0/fluid/V
    foamDictionary system/controlDict -entry functions -remove > /dev/null 2>&1
    cat > system/fluid/blockMeshDict <<EOB
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      blockMeshDict;
}

scale   1;

vertices
(
    (0 -0.05 -0.05) (1 -0.05 -0.05) (1 0.05 -0.05) (0 0.05 -0.05)
    (0 -0.05  0.05) (1 -0.05  0.05) (1 0.05  0.05) (0 0.05  0.05)

    (1 -0.05 -0.05) (2 -0.05 -0.05) (2 0.05 -0.05) (1 0.05 -0.05)
    (1 -0.05  0.05) (2 -0.05  0.05) (2 0.05  0.05) (1 0.05  0.05)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) pipe1 (10 $n1 $n1) simpleGrading (1 1 1)
    hex (8 9 10 11 12 13 14 15) pipe2 (10 $n2 $n2) simpleGrading (1 1 1)
);

boundary
(
    inlet
    {
        type patch;
        faces ((0 4 7 3));
    }
    outlet
    {
        type patch;
        faces ((9 10 14 13));
    }
    pipe1_outletAMI
    {
        type            discontinuousCyclicAMI;
        neighbourPatch  pipe2_inletAMI;
        transform       noOrdering;
        faces           ((1 2 6 5));
    }
    pipe2_inletAMI
    {
        type            discontinuousCyclicAMI;
        neighbourPatch  pipe1_outletAMI;
        transform       noOrdering;
        faces           ((8 12 15 11));
    }
);

defaultPatch
{
    name pipeWall;
    type wall;
}
EOB
    _pipeAllrun
}

# Replaces the boundaryField of 0/fluid/$1 with the entries $2
_pipeBC ()
{
    python3 -I - "0/fluid/$1" "$2" <<'PYEOF'
import sys
path, body = sys.argv[1], sys.argv[2]
s = open(path).read()
i = s.index('boundaryField'); j = s.rindex('}')
open(path, 'w').write(s[:i] + 'boundaryField\n{\n' + body + '\n' + s[j:])
PYEOF
}

# Functions that write to the log, at each time step, the values on the
# patches $@ (one face each, so that the area average is the face value) of
# alphaRhoPhi, p_rgh, U, T and alpha:
#     areaAverage(<patch>) of <field> = <value>
_pipePatchValues ()
{
    local patch
    {
        echo 'functions'
        echo '{'
        for patch in "$@"
        do
            cat <<EOT
    $patch
    {
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        region          fluid;
        regionType      patch;
        name            $patch;
        operation       areaAverage;
        fields          (alphaRhoPhi p_rgh U T alpha);
        writeFields     false;
        writeToFile     false;
        log             true;
    }
EOT
        done
        echo '}'
    } >> system/controlDict
}

# The two pipes of _pipes2 (arguments passed on) set up as in junctionPipes:
# water (rho 998) enters pipe1 at 1 m/s and 300 K; pipe1: fluid fraction
# 0.8, Dh 0.1 m, heated (fixedPower); pipe2: fluid fraction 0.4, Dh 0.01 m;
# outlet at p_rgh 0; conditionalCyclicAMI on U, pressureJumpAMI on p_rgh
# (owner pipe1_outletAMI: source 500 Pa times a table reaching 1 at 2 s,
# loss coefficient 1.5, Bernoulli term, relaxation 0.5),
# discontinuousCyclicAMI on T; 10 s in steps of 0.05 s
_pipeJunctionCase ()
{
    _pipes2 "$@"
    _pipeBC U '    inlet { type fixedValue; value uniform (1 0 0); }
    outlet { type zeroGradient; }
    pipeWall { type slip; }
    ".*AMI" { type conditionalCyclicAMI; patchType discontinuousCyclicAMI; }'
    _pipeBC p_rgh '    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    pipeWall { type zeroGradient; }
    pipe1_outletAMI
    {
        type            pressureJumpAMI;
        patchType       discontinuousCyclicAMI;
        lossCoeff       1.5;
        pSource         uniform 500;
        sourceTable     table ((0 0) (2 1) (100 1));
        underRelaxation 0.5;
    }
    pipe2_inletAMI { type pressureJumpAMI; patchType discontinuousCyclicAMI; }'
    _pipeBC T '    inlet { type fixedValue; value uniform 300; }
    outlet { type zeroGradient; }
    pipeWall { type zeroGradient; }
    ".*AMI" { type discontinuousCyclicAMI; }'
    _thEdit constant/fluid/phaseProperties 'i = t.index("structureProperties"); t = t[:i] + """structureProperties
{
    pipe1
    {
        volumeFraction  0.2;
        Dh              0.1;
        powerModel
        {
            type            fixedPower;
            T               300;
            powerDensity    1e8;
            volumetricArea  40;
            rhoCp           1e6;
        }
    }
    pipe2
    {
        volumeFraction  0.6;
        Dh              0.01;
    }
}

regimeMapModels
{
}

physicsModels
{
    dragModels
    {
        "pipe1:pipe2"
        {
            type    ReynoldsPower;
            coeff   0.316;
            exp     -0.25;
        }
    }
    heatTransferModels
    {
        pipe1
        {
            type    NusseltReynoldsPrandtlPower;
            coeff   0.023;
            expRe   0.8;
            expPr   0.4;
            const   0;
        }
    }
    pairGeometryModels
    {
    }
}
"""'
    _thSet system/controlDict endTime 10
    _thSet system/controlDict deltaT 0.05
    _thSet system/controlDict adjustTimeStep false
    _thSet system/controlDict writeInterval 5
    _thSet system/fluid/fvSolution PIMPLE/pRefCell 0
}

# Writes to the log, at each time step, the sum over the patches $@ of
# alphaRhoPhi: sum(<patch>) of alphaRhoPhi = <value>
_pipePatchSums ()
{
    local patch
    {
        echo 'functions'
        echo '{'
        for patch in "$@"
        do
            cat <<EOT
    ${patch}_sum
    {
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        region          fluid;
        regionType      patch;
        name            $patch;
        operation       sum;
        fields          (alphaRhoPhi);
        writeFields     false;
        writeToFile     false;
        log             true;
    }
EOT
        done
        echo '}'
    } >> system/controlDict
}

# decomposeParDict of the folder $1 (system and system/fluid) for $2
# processors with the method entries $3
_pipeDecompose ()
{
    local d
    for d in "$1/system" "$1/system/fluid"
    do
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains %s;\n%s\n' "$2" "$3" > "$d/decomposeParDict"
    done
}

# Allrun_th that runs, in each folder given as <folder>:<processors>,
# blockMesh (when there is no mesh), the script prepare.sh of the folder if
# any, then GeN-Foam (with more than one processor after decomposePar, with
# mpirun, then reconstructPar of the latest time); log.GeN-Foam and
# log.exitGeN-Foam in each folder. Stops at the first run that fails.
_pipeRunVariants ()
{
    {
        echo '#!/bin/bash'
        echo 'cd ${0%/*} || exit 1'
        echo 'export UCX_VFS_ENABLE=n'
        echo 'for v in '"$*"
        cat <<'SHEOF'
do
    d=${v%:*}; n=${v#*:}
    (
        cd $d || exit 1
        if [ ! -d constant/fluid/polyMesh ]
        then
            blockMesh -region fluid > log.blockMesh 2>&1 || exit 1
        fi
        if [ -f prepare.sh ]
        then
            bash prepare.sh > log.prepare 2>&1 || exit 1
        fi
        if [ "$n" -gt 1 ]
        then
            decomposePar -allRegions -force > log.decomposePar 2>&1 || exit 1
            { mpirun -np $n GeN-Foam -parallel 2>&1; echo $? > log.exitGeN-Foam; } > log.GeN-Foam
            if [ "$(cat log.exitGeN-Foam)" = 0 ]
            then
                reconstructPar -allRegions -latestTime > log.reconstructPar 2>&1 \
                    || { echo "reconstructPar failed in $d"; exit 1; }
            fi
        else
            { GeN-Foam 2>&1; echo $? > log.exitGeN-Foam; } > log.GeN-Foam
        fi
        [ "$(cat log.exitGeN-Foam)" = 0 ]
    ) || exit 1
done
SHEOF
    } > Allrun_th
    chmod +x Allrun_th
}

# prepare.sh of the folder $1 that writes a manual decomposition
# (constant/fluid/cellDecomposition, used by method manual) with
# pipeDecomposition.py and the arguments $2... (see that script)
_pipeManual ()
{
    local d=$1; shift
    local common
    common=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
    echo "python3 -I $common/pipeDecomposition.py . $*" > "$d/prepare.sh"
}

# Appends to Allrun_th the comparison of the fields U, p_rgh and T at the
# latest time of the folders $3... with those of the folder $2, with the
# relative tolerance $1 (pipeCompare.py; output in log.compare, which stops
# the run when a field differs)
_pipeCompare ()
{
    local common
    common=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
    echo "python3 -I $common/pipeCompare.py $* > log.compare 2>&1 || { cat log.compare; exit 1; }" >> Allrun_th
}

#------------------------------------------------------------------------------
# Two-phase thermal-hydraulics (tests/regression/thermalHydraulics/tp*). Most
# cases edit featureCases/1D_PSBT_SC/Phase_Ex1_12223: a 1-D subchannel of 75
# cells along x (1.655 m), water at 14.7 MPa with subcooled boiling, twoPhase,
# 0.6 s
#------------------------------------------------------------------------------

# Sets the PIMPLE entry $1 of fluidRegion to $2
_tpPimple ()
{
    _thSet system/fluidRegion/fvSolution "PIMPLE/$1" "$2"
}

# Allrun_th that runs the copy in the folder serial (serial) and in the case
# folder on $1 processors (decomposePar of fluidRegion, method simple along
# x, reconstructPar of the latest time), then compares the fields $2 (comma
# separated) of fluidRegion at the latest time with the relative tolerance $3
# (pipeCompare.py, output in log.compare)
_tpParallel ()
{
    local common d
    common=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
    mkdir serial
    cp -r 0 constant system serial/
    for d in system system/fluidRegion
    do
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains %s;\nmethod simple;\ncoeffs { n (%s 1 1); }\n' "$1" "$1" > "$d/decomposeParDict"
    done
    cat > Allrun_th <<SHEOF
#!/bin/bash
cd \${0%/*} || exit 1
export UCX_VFS_ENABLE=n
( cd serial && { GeN-Foam 2>&1; echo \$? > log.exitGeN-Foam; } > log.GeN-Foam ) || exit 1
[ "\$(cat serial/log.exitGeN-Foam)" = 0 ] || exit 1
decomposePar -region fluidRegion -force > log.decomposePar 2>&1 || exit 1
{ mpirun -np $1 GeN-Foam -parallel 2>&1; echo \$? > log.exitGeN-Foam; } > log.GeN-Foam
[ "\$(cat log.exitGeN-Foam)" = 0 ] || exit 1
reconstructPar -region fluidRegion -latestTime > log.reconstructPar 2>&1 || exit 1
python3 -I $common/pipeCompare.py --region fluidRegion --fields $2 $3 serial . > log.compare 2>&1 || { cat log.compare; exit 1; }
SHEOF
    chmod +x Allrun_th
}
