# Use the typeface of the ACM template (Linux Libertine) in the figures.
import glob
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
for f in glob.glob("/usr/share/fonts/opentype/linux-libertine/LinLibertine_R*.otf"):
    fm.fontManager.addfont(f)
def use(size):
    plt.rcParams.update({
        "font.family": "Linux Libertine O", "font.size": size,
        "mathtext.fontset": "custom", "mathtext.rm": "Linux Libertine O",
        "mathtext.it": "Linux Libertine O:italic", "mathtext.bf": "Linux Libertine O:bold",
        "mathtext.bfit": "Linux Libertine O:bold:italic",
        "mathtext.fallback": "stix",
    })
