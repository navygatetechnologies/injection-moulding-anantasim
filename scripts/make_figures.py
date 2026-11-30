"""Rebuild every figure from cache/."""
import runpy
from pathlib import Path

HERE = Path(__file__).parent
for name in ("fig_geometry", "fig_materials", "fig_fill", "fig_pressure", "fig_wall_T", "fig_s3", "fig_s4", "fig_s5", "fig_cooling_layout", "fig_c1", "fig_w1"):
    print("==", name)
    runpy.run_path(str(HERE / f"{name}.py"), run_name="__main__")
