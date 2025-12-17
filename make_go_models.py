import numpy as np
import random
import math

################################################################################
# 1. 기본 파라미터
################################################################################

L = 600.0   # 60 nm = 600 Å
lattice_a = 2.46    # graphene lattice constant (Å)
C_C_dist = 1.42     # C–C bond length

# 산화 비율 설정 (Lerf-Klinowski 준수한 가벼운 산화)
O_fraction = 0.30   # 전체 카본 대비 O 비율
OH_fraction = 0.50  # 산소 중 절반 OH, 절반 epoxy

################################################################################
# 2. 헬퍼 함수들
################################################################################

def write_lammps_data(filename, atoms):
    """
    atoms = list of [id, type, q, x, y, z]
    type: 1=C, 2=O, 3=H
    q = 0 (ReaxFF는 charge equilibrate 할 것)
    """
    with open(filename, "w") as f:
        f.write("LAMMPS data file by script\n\n")
        f.write(f"{len(atoms)} atoms\n")
        f.write("3 atom types\n\n")
        f.write(f"0.0 {L} xlo xhi\n")
        f.write(f"0.0 {L} ylo yhi\n")
        f.write(f"-1.0 1.0 zlo zhi\n\n")

        f.write("Atoms\n\n")
        for a in atoms:
            f.write(f"{a[0]} {a[1]} {a[2]} {a[3]} {a[4]} {a[5]}\n")

################################################################################
# 3. 그래핀 생성 (hexagonal lattice)
################################################################################

def generate_graphene_sheet():
    atoms = []
    idcount = 1
    ny = int(L / C_C_dist / np.sqrt(3))
    nx = int(L / C_C_dist)

    for i in range(nx):
        for j in range(ny):
            # 두 개의 basis atom
            x1 = i * C_C_dist
            y1 = j * C_C_dist * np.sqrt(3)
            if j % 2 == 1:
                x1 += C_C_dist / 2

            atoms.append([idcount, 1, 0.0, x1, y1, 0.0]); idcount += 1

            # second atom
            x2 = x1 + C_C_dist / 2
            y2 = y1 + (C_C_dist * np.sqrt(3) / 2)
            atoms.append([idcount, 1, 0.0, x2, y2, 0.0]); idcount += 1

    # 박스 넘어간 원자 필터링
    atoms = [a for a in atoms if (0 < a[3] < L and 0 < a[4] < L)]
    return atoms

################################################################################
# 4. 포어 생성
################################################################################

def punch_nanopores(atoms, pore_list):
    """
    pore_list = [(x_center, y_center, radius), ...] in Å
    """
    new_atoms = []
    for a in atoms:
        x, y = a[3], a[4]
        remove_flag = False
        for (px, py, R) in pore_list:
            if (x - px)**2 + (y - py)**2 <= R**2:
                remove_flag = True
                break
        if not remove_flag:
            new_atoms.append(a)
    return new_atoms

################################################################################
# 5. 산소 / 수소 붙이기 (간단 랜덤 모델)
################################################################################

def oxidize_GO(atoms):
    carbon_indices = [a for a in atoms if a[1] == 1]
    N_C = len(carbon_indices)
    N_O = int(O_fraction * N_C)

    selected_C = random.sample(carbon_indices, N_O)

    idmax = max(a[0] for a in atoms)
    newatoms = atoms.copy()

    for c in selected_C:
        cid, _, _, x, y, z = c

        if random.random() < OH_fraction:
            # OH group
            idmax += 1
            newatoms.append([idmax, 2, 0.0, x, y, z+1.0])
            idmax += 1
            newatoms.append([idmax, 3, 0.0, x, y, z+2.0])
        else:
            # epoxy: oxygen placed above center
            idmax += 1
            newatoms.append([idmax, 2, 0.0, x, y, z+1.5])

    return newatoms

################################################################################
# 6. COOH on edges (outer boundary + pore boundaries)
################################################################################

def add_COOH_edges(atoms):
    newatoms = atoms.copy()
    idmax = max(a[0] for a in atoms)

    for a in atoms:
        cid, typ, q, x, y, z = a
        if typ != 1:
            continue

        # outer boundary
        if x < 10 or x > L-10 or y < 10 or y > L-10:
            # add COOH
            idmax += 1
            newatoms.append([idmax, 2, 0.0, x, y, z+1.3])   # C=O
            idmax += 1
            newatoms.append([idmax, 2, 0.0, x, y, z+2.6])   # O-H oxygen
            idmax += 1
            newatoms.append([idmax, 3, 0.0, x, y, z+3.5])   # H
    return newatoms


################################################################################
# === MAIN GENERATION ===
################################################################################

print("Generating base graphene (60×60 nm)...")
base = generate_graphene_sheet()

# Dense GO
go_dense = oxidize_GO(base)
go_dense = add_COOH_edges(go_dense)
write_lammps_data("GO_dense_60.data", go_dense)
print("→ GO_dense_60.data 완료")

# 10 nm pores = radius 5 nm = 50 Å
print("Generating 10 nm pore × 3 model...")
p10 = [(150,150,50), (300,300,50), (450,150,50)]  # 예시 좌표: 균등 분포
go_p10 = punch_nanopores(go_dense, p10)
write_lammps_data("GO_npore10nm3_60.data", go_p10)
print("→ GO_npore10nm3_60.data 완료")

# 5 nm pores = radius 2.5 nm = 25 Å
print("Generating 5 nm pore × 6 model...")
p5 = [
    (120,120,25),(240,120,25),(360,120,25),
    (120,360,25),(240,360,25),(360,360,25)
]
go_p5 = punch_nanopores(go_dense, p5)
write_lammps_data("GO_npore5nm6_60.data", go_p5)
print("→ GO_npore5nm6_60.data 완료")

print("All done.")
