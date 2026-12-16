"""Low-resolution navigation preview; never a submission export."""


def save_preview(fig, path):
    fig.savefig(path, dpi=140)
