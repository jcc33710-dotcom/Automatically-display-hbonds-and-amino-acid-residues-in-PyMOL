from pymol import cmd, stored
import os
import glob

AA_ONELETTER = {
    'ALA':'A','CYS':'C','ASP':'D','GLU':'E','PHE':'F',
    'GLY':'G','HIS':'H','ILE':'I','LYS':'K','LEU':'L',
    'MET':'M','ASN':'N','PRO':'P','GLN':'Q','ARG':'R',
    'SER':'S','THR':'T','VAL':'V','TRP':'W','TYR':'Y'
}

def process_one_structure(cif_file, out_dir, cutoff=3.6):
    """
    对单个 cif 文件：
    1. 查找链间氢键
    2. 着色
    3. sticks + label
    4. 显示氢键
    5. 输出两张图
    6. 保存 pse
    """

    basename = os.path.splitext(os.path.basename(cif_file))[0]
    print(f'Processing: {basename}')

    cmd.reinitialize()
    cmd.load(cif_file, basename)

    chains = ['A', 'B', 'C']

    # =========================
    # 1. 设置链颜色
    # =========================
    cmd.set_color('chainA_color', [0xF2/255.0, 0xE0/255.0, 0xBD/255.0])
    cmd.set_color('chainB_color', [0xB0/255.0, 0xEB/255.0, 0xB8/255.0])
    cmd.set_color('chainC_color', [0x7F/255.0, 0x7F/255.0, 0xC6/255.0])

    cmd.color('chainA_color', 'chain A')
    cmd.color('chainB_color', 'chain B')
    cmd.color('chainC_color', 'chain C')

    # =========================
    # 2. 查找氢键残基 + 氢键
    # =========================
    hbond_res_sels = []

    for i in chains:
        for j in chains:
            if i == j:
                continue

            sel1 = f"hb_{i}_{j}_don_acc"
            sel2 = f"hb_{i}_{j}_acc_don"

            cmd.select(sel1,
                       f"byres (chain {i} and donor) within {cutoff} of (chain {j} and acceptor)")
            cmd.select(sel2,
                       f"byres (chain {i} and acceptor) within {cutoff} of (chain {j} and donor)")

            hbond_res_sels.extend([sel1, sel2])

            cmd.distance(f"dist_{i}_{j}_don_acc",
                         f"chain {i} and donor",
                         f"chain {j} and acceptor",
                         cutoff)

            cmd.distance(f"dist_{i}_{j}_acc_don",
                         f"chain {i} and acceptor",
                         f"chain {j} and donor",
                         cutoff)

    cmd.select("all_hbond_residues", " or ".join(hbond_res_sels))

    # =========================
    # 3. 显示 sticks + label
    # =========================
    cmd.show("sticks", "all_hbond_residues")
    stored.resi_labels = {}

    cmd.iterate(
        "all_hbond_residues and name CA",
        "stored.resi_labels[(chain, resi)] = resn",
    )

    for (chain, resi), resn in stored.resi_labels.items():
        one = AA_ONELETTER.get(resn, 'X')
        sel = f"chain {chain} and resi {resi} and name CA"

        cmd.label(sel, f"'{one}{resi}'")

        # ===== 新增：局部偏移 label（Å）=====
        cmd.set("label_position", [1.5, 1.5, 1.5], sel)


    # =========================
    # 4. 氢键显示样式
    # =========================
    cmd.set("dash_color", "yellow")
    cmd.set("dash_width", 2.0)
    # =========================
    # 文字样式（统一设置）
    # =========================
    cmd.set("label_color", "black")
    # label 大小（推荐论文级）
    cmd.set("label_size", 3.0)   # 单位 Å

    # ====== 新增：label 偏移 + 引线 ======
    # 打开标注引线
    cmd.set("label_connector", 1)
    cmd.set("label_connector_color", "gray70")
    cmd.set("label_connector_width", 1.0)

    cmd.zoom("all_hbond_residues", buffer=6)

    # =========================
    # 5. 图 1：白色背景-无label
    # =========================
    cmd.hide("labels", "all")
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)

    img1 = os.path.join(out_dir, f"{basename}_view1_white.png")
    cmd.png(img1, width=1800, height=1200, dpi=300, ray=1)

    # =========================
    # 6. 图 2：chain 半透明 + 灰色背景
    # =========================
    cmd.show("labels", "all_hbond_residues and name CA")
    cmd.show("labels", "dist_*")
    cmd.bg_color("gray70")

    # 仅对 chain 设置透明度
    cmd.set("cartoon_transparency", 0.8, "chain A+B+C")
    cmd.set("stick_transparency", 0.8, "chain A+B+C")

    # 还原氢键残基与氢键本身
    cmd.set("stick_transparency", 0.0, "all_hbond_residues")
    cmd.set("dash_transparency", 0.0)

    img2 = os.path.join(out_dir, f"{basename}_view2_transparent.png")
    cmd.png(img2, width=1800, height=1200, dpi=300, ray=1)

    # =========================
    # 7. 保存 pse
    # =========================
    pse_path = os.path.join(out_dir, f"{basename}.pse")
    cmd.save(pse_path)

    print(f"Saved images and pse for {basename}")


def batch_process(root_dir):
    """
    批量处理 root_dir 下所有子目录中的 *_model_0.cif
    所有输出统一放到 root_dir/pymol_output/
    """
    cif_files = glob.glob(
        os.path.join(root_dir, "**", "*_model_0.cif"),
        recursive=True
    )

    print(f"Found {len(cif_files)} cif files")

    # ⭐ 统一的总输出目录（与子目录平行）
    global_out_dir = os.path.join(root_dir, "pymol_output")
    os.makedirs(global_out_dir, exist_ok=True)

    for cif in cif_files:
        basename = os.path.splitext(os.path.basename(cif))[0]

        # ⭐ 每个模型一个子文件夹，避免文件名冲突
        model_out_dir = os.path.join(global_out_dir, basename)
        os.makedirs(model_out_dir, exist_ok=True)

        process_one_structure(cif, model_out_dir)



# =========================
# 修改这里为你的总目录路径
# =========================
batch_process("C:/Users/Lenovo/Desktop/jyc毕业论文/实验数据/AF3/筛选ipTM/SCOOOP12_MIK2")
