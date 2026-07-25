#!/usr/bin/env bash
set -Eeuo pipefail

# INH | Son 10 ns MM-GBSA + explicit per-residue decomposition
# Girdiler:
#   INH.itp, md_0_100.gro, md_0_100.tpr,
#   md_0_100_fit.xtc, topol.top, index.ndx
#
# md_0_100_fit.xtc zaten fit edilmiştir. Bu betik İKİNCİ KEZ FIT uygulamaz.
# Yalnızca son 10 ns kesilir ve molekül bütünlüğü/PBC için
# whole -> nojump -> center/-pbc mol uygulanır.
# Test başarılı olursa tam hesap 8 MPI ile otomatik başlar.

GMX="${GMX:-gmx}"
MMPBSA="${MMPBSA:-gmx_MMPBSA}"
FULL_NPROC="${FULL_NPROC:-8}"
CUTOFF_ANGSTROM="${CUTOFF_ANGSTROM:-6.0}"

ITP="INH.itp"
GRO="md_0_100.gro"
XTC="md_0_100_fit.xtc"
TOP="topol.top"
SRC_NDX="index.ndx"

COMPAT_MDP="mmgbsa_compat.mdp"
COMPAT_TPR="md_compat_2023.tpr"
NDX="index_MMPBSA.ndx"

BASE_IN="mmpbsa.in"
TEST_IN="gmx_MMPBSA_last10_TEST.in"
FULL_IN="gmx_MMPBSA_last10_FULL.in"

RAW="md_last10_raw.xtc"
WHOLE="md_last10_whole.xtc"
NOJUMP="md_last10_nojump.xtc"
CENTERED="md_last10_prepared_from_existing_fit.xtc"
FIT="$CENTERED"

RAW_PDB="md_lastframe_full_raw.pdb"
CS_PDB="md_lastframe_full_matched.pdb"
CR_PDB="complex_reference_matched.pdb"

die(){ echo; echo "HATA: $*" >&2; exit 1; }

group_id(){
    local target="$1" file="$2"
    awk -v target="$target" '
    BEGIN{n=0}
    /^[[:space:]]*\[/{
        x=$0
        sub(/^[[:space:]]*\[[[:space:]]*/,"",x)
        sub(/[[:space:]]*\][[:space:]]*$/,"",x)
        if(x==target){print n; exit}
        n++
    }' "$file"
}

show_groups(){
    awk '
    BEGIN{n=0}
    /^[[:space:]]*\[/{
        x=$0
        sub(/^[[:space:]]*\[[[:space:]]*/,"",x)
        sub(/[[:space:]]*\][[:space:]]*$/,"",x)
        printf "%3d  %s\n",n,x
        n++
    }' "$1"
}

bad_log(){
    grep -Eqi \
        'MMPBSA_Error|Some energy terms are undefined|There is no match between the complex and the reference|Must have at least as many frames as processors|Traceback \(most recent call last\)|(^|[^A-Za-z])NaN([^A-Za-z]|$)|Infinity' \
        "$1"
}

# 1) Kontroller
for f in "$ITP" "$GRO" "$XTC" "$TOP" "$SRC_NDX"; do
    [[ -s "$f" ]] || die "$f bulunamadı veya boş."
done
for p in "$GMX" "$MMPBSA" mpirun python3; do
    command -v "$p" >/dev/null 2>&1 || die "Program bulunamadı: $p"
done
grep -Fq "$ITP" "$TOP" || die "$TOP içinde $ITP include satırı yok."

echo "GROMACS    : $(command -v "$GMX")"
echo "Girdi XTC  : $XTC (zaten fit edilmiş)"
echo "İkinci fit : uygulanmayacak"
echo "gmx_MMPBSA : $(command -v "$MMPBSA")"
echo "Tam MPI    : $FULL_NPROC"
echo "Cutoff     : ${CUTOFF_ANGSTROM} Å"

# 2) Ligand residue adı
LIG_RES="$(
awk '
BEGIN{a=0}
/^[[:space:]]*\[[[:space:]]*atoms[[:space:]]*\]/{a=1;next}
/^[[:space:]]*\[/{if(a)exit}
a && $0 !~ /^[[:space:]]*[;#]/ && NF>=4{print $4;exit}
' "$ITP"
)"
[[ -n "$LIG_RES" ]] || die "$ITP içinden ligand residue adı okunamadı."
echo "Ligand residue adı: $LIG_RES"

# 3) GROMACS 2023 uyumlu analiz TPR'si
cat > "$COMPAT_MDP" <<'MDP'
integrator              = md
nsteps                  = 0
dt                      = 0.002
continuation            = yes
gen_vel                 = no
constraints             = h-bonds
constraint_algorithm    = lincs
lincs_iter              = 1
lincs_order             = 4
cutoff-scheme           = Verlet
nstlist                 = 20
rlist                   = 1.0
coulombtype             = PME
rcoulomb                = 1.0
fourierspacing          = 0.12
pme_order               = 4
vdwtype                 = Cut-off
rvdw                    = 1.0
pbc                     = xyz
MDP

rm -f "$COMPAT_TPR" compat_grompp.log compat_grompp_maxwarn.log compat_dump.log

set +e
"$GMX" grompp \
    -f "$COMPAT_MDP" -c "$GRO" -r "$GRO" -p "$TOP" \
    -o "$COMPAT_TPR" -po mmgbsa_compat_processed.mdp \
    2>&1 | tee compat_grompp.log
GROMPP_RC="${PIPESTATUS[0]}"
set -e

if (( GROMPP_RC != 0 )); then
    if grep -q 'Too many warnings (1)' compat_grompp.log &&
       grep -q 'estimated oscillational period' compat_grompp.log; then
        "$GMX" grompp \
            -f "$COMPAT_MDP" -c "$GRO" -r "$GRO" -p "$TOP" \
            -o "$COMPAT_TPR" -po mmgbsa_compat_processed.mdp \
            -maxwarn 1 2>&1 | tee compat_grompp_maxwarn.log
    else
        tail -n 80 compat_grompp.log
        die "Uyumlu analiz TPR'si oluşturulamadı."
    fi
fi

[[ -s "$COMPAT_TPR" ]] || die "$COMPAT_TPR oluşmadı."
"$GMX" dump -s "$COMPAT_TPR" >/dev/null 2>compat_dump.log ||
    { tail -n 50 compat_dump.log; die "$COMPAT_TPR okunamadı."; }
echo "OK: $COMPAT_TPR hazır."

# 4) İndeks grupları
cp -f "$SRC_NDX" "$NDX"
SYS_ID="$(group_id System "$NDX")"
PROT_ID="$(group_id Protein "$NDX")"
[[ -n "$SYS_ID" ]] || die "System grubu yok."
[[ -n "$PROT_ID" ]] || die "Protein grubu yok."

LIG_GROUP=""
for candidate in "$LIG_RES" INH UNL LIG Ligand; do
    [[ -n "$(group_id "$candidate" "$NDX")" ]] && { LIG_GROUP="$candidate"; break; }
done

if [[ -z "$LIG_GROUP" ]]; then
    N="$(grep -c '^[[:space:]]*\[' "$NDX")"
    printf "r %s\nname %s Ligand\nq\n" "$LIG_RES" "$N" |
        "$GMX" make_ndx -f "$COMPAT_TPR" -n "$NDX" \
        -o index_add_ligand.ndx 2>&1 | tee make_ndx_ligand.log
    [[ -s index_add_ligand.ndx ]] || die "Ligand grubu oluşturulamadı."
    mv -f index_add_ligand.ndx "$NDX"
    LIG_GROUP="Ligand"
fi

LIG_ID="$(group_id "$LIG_GROUP" "$NDX")"
[[ -n "$LIG_ID" ]] || { show_groups "$NDX"; die "Ligand ID bulunamadı."; }

COM_ID="$(group_id Protein_Ligand "$NDX")"
if [[ -z "$COM_ID" ]]; then
    N="$(grep -c '^[[:space:]]*\[' "$NDX")"
    printf "%s | %s\nname %s Protein_Ligand\nq\n" "$PROT_ID" "$LIG_ID" "$N" |
        "$GMX" make_ndx -f "$COMPAT_TPR" -n "$NDX" \
        -o index_add_complex.ndx 2>&1 | tee make_ndx_complex.log
    [[ -s index_add_complex.ndx ]] || die "Protein_Ligand grubu oluşturulamadı."
    mv -f index_add_complex.ndx "$NDX"
    COM_ID="$(group_id Protein_Ligand "$NDX")"
fi
[[ -n "$COM_ID" ]] || die "Protein_Ligand ID bulunamadı."

echo "System=$SYS_ID Protein=$PROT_ID $LIG_GROUP=$LIG_ID Protein_Ligand=$COM_ID"

# 5) Son 10 ns zaman aralığı
"$GMX" check -f "$XTC" 2>&1 | tee full_xtc_check.log
END_PS="$(
awk '
/Last frame/{
 for(i=1;i<=NF;i++) if($i=="time"){
   x=$(i+1); gsub(/[^0-9.+-]/,"",x); print x
 }
}' full_xtc_check.log | tail -n1
)"
[[ -n "$END_PS" ]] || END_PS="100000.000"
START_PS="$(awk -v e="$END_PS" 'BEGIN{s=e-10000;if(s<0)exit 1;printf "%.3f",s}')" ||
    die "Trajektori 10 ns'den kısa."
echo "Analiz aralığı: ${START_PS}-${END_PS} ps"

# 6) Fit edilmiş trajektoriden son 10 ns hazırlığı (ikinci fit yok)
rm -f "$RAW" "$WHOLE" "$NOJUMP" "$CENTERED" "$FIT" \
      last10_check.log "$RAW_PDB" "$CS_PDB" "$CR_PDB" \
      decomp_print_res_mask.txt decomp_contact_residues.txt \
      protein_ligand_minimum_distance.txt "$TEST_IN" "$FULL_IN"

printf "%s\n" "$SYS_ID" |
"$GMX" trjconv -s "$COMPAT_TPR" -f "$XTC" -n "$NDX" \
    -o "$RAW" -b "$START_PS" -e "$END_PS"
[[ -s "$RAW" ]] || die "$RAW oluşmadı."

printf "%s\n" "$SYS_ID" |
"$GMX" trjconv -s "$COMPAT_TPR" -f "$RAW" -n "$NDX" \
    -o "$WHOLE" -pbc whole
[[ -s "$WHOLE" ]] || die "$WHOLE oluşmadı."

printf "%s\n" "$SYS_ID" |
"$GMX" trjconv -s "$COMPAT_TPR" -f "$WHOLE" -n "$NDX" \
    -o "$NOJUMP" -pbc nojump
[[ -s "$NOJUMP" ]] || die "$NOJUMP oluşmadı."

printf "%s\n%s\n" "$COM_ID" "$SYS_ID" |
"$GMX" trjconv -s "$COMPAT_TPR" -f "$NOJUMP" -n "$NDX" \
    -o "$CENTERED" -center -pbc mol -ur compact
[[ -s "$CENTERED" ]] || die "$CENTERED oluşmadı."

echo "Girdi trajektori zaten fit edilmiş olduğu için ikinci fit uygulanmadı."
[[ -s "$FIT" ]] || die "$FIT oluşmadı."

"$GMX" check -f "$FIT" 2>&1 | tee last10_check.log
FRAMES="$(awk '/^[[:space:]]*Coords[[:space:]]+/{print $2;exit}' last10_check.log)"
[[ -n "$FRAMES" ]] || FRAMES=1001
(( FRAMES >= 2 )) || die "Yeterli frame yok."

TEST_INTERVAL="$(( (FRAMES - 1) / 2 ))"
(( TEST_INTERVAL >= 1 )) || TEST_INTERVAL=1
TEST_FRAMES="$(( ((FRAMES - 1) / TEST_INTERVAL) + 1 ))"
(( TEST_FRAMES < FULL_NPROC )) && TEST_NPROC="$TEST_FRAMES" || TEST_NPROC="$FULL_NPROC"
(( FRAMES < FULL_NPROC )) && FULL_RUN_NPROC="$FRAMES" || FULL_RUN_NPROC="$FULL_NPROC"

echo "Frame=$FRAMES TestFrame=$TEST_FRAMES TestMPI=$TEST_NPROC FullMPI=$FULL_RUN_NPROC"

# 7) Son frame PDB
printf "%s\n" "$SYS_ID" |
"$GMX" trjconv -s "$COMPAT_TPR" -f "$FIT" -n "$NDX" \
    -o "$RAW_PDB" -dump "$END_PS"
[[ -s "$RAW_PDB" ]] || die "$RAW_PDB oluşmadı."

# 8) Aynı numaralandırmalı -cs/-cr ve explicit print_res
python3 - "$NDX" "$RAW_PDB" "$CS_PDB" "$CR_PDB" \
    "$CUTOFF_ANGSTROM" "$LIG_GROUP" "$LIG_RES" <<'PYCONTACT'
from pathlib import Path
import math, re, sys

ndx_path, src_path, cs_path, cr_path = map(Path, sys.argv[1:5])
cutoff=float(sys.argv[5]); lig_group=sys.argv[6]; lig_res=sys.argv[7]

def read_ndx(p):
    groups={}; cur=None
    for raw in p.read_text(errors="replace").splitlines():
        s=raw.strip()
        if s.startswith("[") and s.endswith("]"):
            cur=s[1:-1].strip(); groups[cur]=[]
        elif cur and s:
            groups[cur].extend(map(int,s.split()))
    return groups

def is_h(atom, element):
    if element.strip().upper() in {"H","D"}: return True
    return re.sub(r"^[0-9]+","",atom.strip().upper()).startswith(("H","D"))

g=read_ndx(ndx_path)
if "Protein" not in g or lig_group not in g:
    raise SystemExit("HATA: Protein/ligand grubu indeks içinde yok.")
prot=set(g["Protein"]); lig=set(g[lig_group])

full=[]; ref=[]; residue_map={}; resnames={}; pcoords={}; lcoords=[]
prot_count=lig_count=atom_count=res_count=0
prev_prot_key=None; prev_ref_chain=None

for raw in src_path.read_text(errors="replace").splitlines():
    if not raw.startswith(("ATOM  ","HETATM")):
        if raw.startswith(("CRYST1","MODEL","ENDMDL","TITLE","REMARK")): full.append(raw)
        continue
    line=raw.ljust(80)
    atom_count+=1
    atom_index=atom_count
    atom=line[12:16].strip(); res=line[17:20].strip()
    ochain=line[21:22]; ores=line[22:26]; icode=line[26:27]
    element=line[76:78]
    x=float(line[30:38]); y=float(line[38:46]); z=float(line[46:54])
    heavy=not is_h(atom,element)

    if atom_index in prot:
        prot_count+=1
        key=(ochain,ores,icode,res)
        if key!=prev_prot_key:
            res_count+=1; residue_map[key]=res_count; prev_prot_key=key
        chain="A"; resid=residue_map[key]; resnames[resid]=res
        if heavy: pcoords.setdefault(resid,[]).append((x,y,z))
    elif atom_index in lig:
        lig_count+=1; chain="B"; resid=1
        if heavy: lcoords.append((x,y,z))
    else:
        full.append(raw); continue

    rewritten=(line[:21]+chain+f"{resid:4d}"+line[26:]).rstrip()
    full.append(rewritten)
    # -cr referansı kompleksin tüm atomlarını aynı sırayla içerir.
    if prev_ref_chain is not None and chain!=prev_ref_chain: ref.append("TER")
    ref.append(rewritten); prev_ref_chain=chain

if prot_count!=len(prot):
    raise SystemExit(f"HATA: Protein atom sayısı eşleşmiyor: index={len(prot)} PDB={prot_count}")
if lig_count!=len(lig):
    raise SystemExit(f"HATA: Ligand atom sayısı eşleşmiyor: index={len(lig)} PDB={lig_count}")
if not pcoords or not lcoords:
    raise SystemExit("HATA: Protein/ligand ağır atom koordinatları eksik.")

mind=float("inf"); selected=[]; c2=cutoff*cutoff
for r,coords in pcoords.items():
    hit=False
    for px,py,pz in coords:
        for lx,ly,lz in lcoords:
            d2=(px-lx)**2+(py-ly)**2+(pz-lz)**2
            mind=min(mind,math.sqrt(d2))
            if d2<=c2: hit=True
    if hit: selected.append(r)

if not selected:
    raise SystemExit(f"HATA: {cutoff:.1f} Å içinde residue yok; minimum mesafe={mind:.3f} Å")

mask=f"A/{','.join(map(str,selected))} B/1"
full.append("END"); ref.extend(["TER","END"])
cs_path.write_text("\n".join(full)+"\n")
cr_path.write_text("\n".join(ref)+"\n")
Path("decomp_print_res_mask.txt").write_text(mask+"\n")
Path("protein_ligand_minimum_distance.txt").write_text(
    f"Minimum protein-{lig_res} heavy-atom distance = {mind:.3f} Angstrom\n"
)
rows=[f"Cutoff = {cutoff:.1f} Angstrom",
      f"Minimum distance = {mind:.3f} Angstrom",
      f"Selected protein residues = {len(selected)}",""]
rows += [f"A/{r:4d}  {resnames.get(r,'UNK')}" for r in selected]
rows.append(f"B/1     {lig_res}")
Path("decomp_contact_residues.txt").write_text("\n".join(rows)+"\n")
print(f"Protein residues={res_count}, selected={len(selected)}, min distance={mind:.3f} Å")
print(mask)
PYCONTACT

[[ -s "$CS_PDB" && -s "$CR_PDB" && -s decomp_print_res_mask.txt ]] ||
    die "Eşleşen PDB/mask dosyaları oluşmadı."

cat protein_ligand_minimum_distance.txt
cat decomp_contact_residues.txt
echo "print_res=$(cat decomp_print_res_mask.txt)"

# 9) Temel MM-GBSA girdisi yoksa oluştur
if [[ ! -s "$BASE_IN" ]]; then
cat > "$BASE_IN" <<'MMPBSA'
&general
  sys_name="INH_last10ns",
  startframe=1,
  endframe=1001,
  interval=1,
  verbose=1,
  PBRadii=3,
/
&gb
  igb=5,
  saltcon=0.150,
/
MMPBSA
echo "mmpbsa.in oluşturuldu: igb=5, saltcon=0.150 M, PBRadii=3."
else
echo "Mevcut mmpbsa.in kullanılacak."
fi

# 10) Test/full inputları
MASK="$(cat decomp_print_res_mask.txt)"
python3 - "$BASE_IN" "$FRAMES" "$TEST_INTERVAL" "$MASK" "$TEST_IN" "$FULL_IN" <<'PYINPUT'
from pathlib import Path
import re,sys
src=Path(sys.argv[1]).read_text(errors="replace")
frames=int(sys.argv[2]); testint=int(sys.argv[3]); mask=sys.argv[4]
test=Path(sys.argv[5]); full=Path(sys.argv[6])

def make(path,interval):
    t=re.sub(r"(?ims)^[ \t]*&decomp\b.*?^[ \t]*/[ \t]*$","",src)
    if not re.search(r"(?im)^\s*&general\b",t):
        raise SystemExit("HATA: &general bölümü yok.")
    for key,val in {"startframe":"1","endframe":str(frames),"interval":str(interval)}.items():
        pat=rf"(?im)^\s*{key}\s*=.*$"; rep=f"  {key} = {val},"
        if re.search(pat,t): t=re.sub(pat,rep,t)
        else: t=re.sub(r"(?im)^(\s*&general\b.*)$",rf"\1\n{rep}",t,count=1)
    decomp=(
        "\n&decomp\n"
        "  idecomp=2,\n"
        "  dec_verbose=1,\n"
        f"  print_res=\"{mask}\",\n"
        "/\n"
    )
    path.write_text(t.rstrip()+decomp)
make(test,testint); make(full,1)
PYINPUT

# 11) Test
rm -rf _GMXMMPBSA_* 2>/dev/null || true
rm -f gmx_MMPBSA.log TEST_RESULTS_MMPBSA_INH.* TEST_DECOMP_MMPBSA_INH.* TEST_MMGBSA_INH.log

echo "TEST: frames=$TEST_FRAMES MPI=$TEST_NPROC"
set +e
mpirun -np "$TEST_NPROC" "$MMPBSA" \
    -O -i "$TEST_IN" -cs "$CS_PDB" -cr "$CR_PDB" -ct "$FIT" \
    -ci "$NDX" -cg "$PROT_ID" "$LIG_ID" -cp "$TOP" \
    -o TEST_RESULTS_MMPBSA_INH.dat -eo TEST_RESULTS_MMPBSA_INH.csv \
    -do TEST_DECOMP_MMPBSA_INH.dat -deo TEST_DECOMP_MMPBSA_INH.csv \
    -nogui 2>&1 | tee TEST_MMGBSA_INH.log
TEST_RC="${PIPESTATUS[0]}"
set -e

(( TEST_RC==0 )) || die "Test başarısız; tam hesap başlatılmadı."
bad_log TEST_MMGBSA_INH.log && die "Test logunda kritik hata var."
[[ -s TEST_RESULTS_MMPBSA_INH.dat && -s TEST_DECOMP_MMPBSA_INH.dat ]] ||
    die "Test çıktı dosyaları eksik."

echo "TEST BAŞARILI. Tam hesap başlıyor."

# 12) Tam hesap
rm -rf _GMXMMPBSA_* 2>/dev/null || true
rm -f gmx_MMPBSA.log FINAL_RESULTS_MMPBSA_last10ns_INH.* \
      FINAL_DECOMP_MMPBSA_last10ns_INH.* FINAL_MMGBSA_INH.log

mpirun -np "$FULL_RUN_NPROC" "$MMPBSA" \
    -O -i "$FULL_IN" -cs "$CS_PDB" -cr "$CR_PDB" -ct "$FIT" \
    -ci "$NDX" -cg "$PROT_ID" "$LIG_ID" -cp "$TOP" \
    -o FINAL_RESULTS_MMPBSA_last10ns_INH.dat \
    -eo FINAL_RESULTS_MMPBSA_last10ns_INH.csv \
    -do FINAL_DECOMP_MMPBSA_last10ns_INH.dat \
    -deo FINAL_DECOMP_MMPBSA_last10ns_INH.csv \
    -nogui 2>&1 | tee FINAL_MMGBSA_INH.log

bad_log FINAL_MMGBSA_INH.log && die "Tam hesap logunda kritik hata var."
[[ -s FINAL_RESULTS_MMPBSA_last10ns_INH.dat ]] || die "MM-GBSA sonucu eksik."
[[ -s FINAL_DECOMP_MMPBSA_last10ns_INH.dat ]] || die "Decomposition sonucu eksik."

echo
echo "BAŞARILI:"
ls -lh FINAL_RESULTS_MMPBSA_last10ns_INH.dat \
       FINAL_RESULTS_MMPBSA_last10ns_INH.csv \
       FINAL_DECOMP_MMPBSA_last10ns_INH.dat \
       FINAL_DECOMP_MMPBSA_last10ns_INH.csv
