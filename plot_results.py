import re
import subprocess
import sys
from pathlib import Path
import matplotlib.pyplot as plt


def run_solver() -> str:
    exe = Path("build/qpd_solver.exe" if sys.platform == "win32" else "build/qpd_solver")
    if not exe.exists():
        raise FileNotFoundError(
            f"{exe} not found. Compile the C solver first (e.g., run 'make' or the gcc command)."
        )
    result = subprocess.run([str(exe)], capture_output=True, text=True, check=True)
    return result.stdout


def parse_output(text: str):
    baseline = {"omega": [], "T_AB": [], "T_BA": [], "ratio": []}
    phason = {"omega": [], "T_AB": [], "T_BA": [], "ratio": []}
    localizer = []

    section = None
    sweep_re = re.compile(
        r"omega=([0-9.eE+-]+)\s*\|\s*T_AB=([0-9.eE+-]+)\s*\|\s*T_BA=([0-9.eE+-]+)\s*\|\s*Ratio=([0-9.eE+-]+)"
    )
    loc_re = re.compile(
        r"^(.*?)\s*\([^)]*\)\s*\|\s*Sig=([0-9+-]+)\s*\|\s*Localizer Gap=([0-9.eE+-]+)"
    )

    for line in text.splitlines():
        if "Baseline Non-Reciprocal" in line:
            section = "baseline"
            continue
        if "Post-Phason Flip" in line:
            section = "phason"
            continue
        if "Spectral Localizer" in line:
            section = "localizer"
            continue

        if section in ("baseline", "phason"):
            m = sweep_re.search(line)
            if m:
                target = baseline if section == "baseline" else phason
                target["omega"].append(float(m.group(1)))
                target["T_AB"].append(float(m.group(2)))
                target["T_BA"].append(float(m.group(3)))
                target["ratio"].append(float(m.group(4)))
        elif section == "localizer":
            m = loc_re.search(line)
            if m:
                localizer.append((m.group(1).strip(), int(m.group(2)), float(m.group(3))))

    return baseline, phason, localizer


def make_plot(baseline, phason, localizer, out_path="qpd_results.png"):
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))

    axes[0].plot(baseline["omega"], baseline["ratio"], "o--", label="Baseline", color="tab:blue")
    axes[0].plot(phason["omega"], phason["ratio"], "s-", label="Post-Phason Flip (Node 55)", color="tab:red")
    axes[0].set_title("Transmission Ratio ($T_{AB} / T_{BA}$)")
    axes[0].set_xlabel(r"Frequency $\omega$")
    axes[0].set_ylabel("Ratio")
    axes[0].set_ylim(0.5, 1.15)
    axes[0].grid(True, alpha=0.3)
    axes[0].legend()

    axes[1].plot(phason["omega"], phason["T_AB"], "o-", label=r"$T_{AB}$ (Forward)", color="tab:green")
    axes[1].plot(phason["omega"], phason["T_BA"], "^-", label=r"$T_{BA}$ (Backward)", color="tab:orange")
    axes[1].set_title("Post-Phason Transmission Energy")
    axes[1].set_xlabel(r"Frequency $\omega$")
    axes[1].set_ylabel("Transmitted Energy")
    axes[1].set_yscale("log")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend()

    labels = [item[0] for item in localizer]
    gaps = [item[2] for item in localizer]
    axes[2].bar(labels, gaps, color=["tab:purple", "tab:cyan"][: len(labels)])
    axes[2].set_title("Spectral Localizer Gap")
    axes[2].set_ylabel("Localizer Gap")
    axes[2].grid(axis="y", alpha=0.3)

    plt.tight_layout()
    plt.savefig(out_path, dpi=150)
    print(f"Saved plot to {out_path}")
    plt.show()


if __name__ == "__main__":
    output = run_solver()
    print(output)
    baseline, phason, localizer = parse_output(output)
    make_plot(baseline, phason, localizer)

#fuckingkillme ts is so ass
