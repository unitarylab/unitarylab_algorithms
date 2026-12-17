"""Plot completed glued-trees time scans."""


def plot_results(report, filepath: str) -> None:
    """Save exit-state probability versus evolution time."""
    import matplotlib  # pylint: disable=import-outside-toplevel

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt  # pylint: disable=import-outside-toplevel

    rows = report["rows"]
    figure, axis = plt.subplots(figsize=(8, 4.5), constrained_layout=True)
    axis.plot(
        [row["time"] for row in rows],
        [row["sampled_probability"] for row in rows],
        "o-",
    )
    axis.set(xlabel="Evolution time", ylabel="Exit-state probability (sampled)")
    axis.set_title(
        f"Glued Trees: {report['qubits']} qubits, exit |{report['exit_bits']}>"
    )
    figure.savefig(filepath, dpi=160)
    plt.close(figure)
