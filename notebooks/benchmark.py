"""SI model evaluation. See Revision.md for setup and output paths."""

import argparse

from revision import CATALOG, GROUPS


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("list", help="Print the fixed Table S12 catalog")
    sub.add_parser("archive", help="Recalculate tables from archived out-of-fold predictions")
    curve = sub.add_parser("trajectory", help="Rebuild the 23 repeated-CV checkpoints in Fig. 3b")
    mode = curve.add_mutually_exclusive_group()
    mode.add_argument("--refit", action="store_true", help="Fit all ten splits at every checkpoint")
    mode.add_argument("--seed-one", action="store_true", help="Refit only the seed-1 comparison")
    curve.add_argument("--jobs", type=int, default=4, help="CPU folds in parallel")
    fit = sub.add_parser("fit", help="Train or resume folds from the frozen data")
    fit.add_argument("group", choices=[*GROUPS, "stages", "all"])
    fit.add_argument("--jobs", type=int, default=4, help="CPU folds in parallel")
    sub.add_parser("summarize", help="Verify and combine all refitted folds")
    args = parser.parse_args()
    if args.command == "list":
        for i, row in enumerate(CATALOG, 1):
            print(f"{i:2d}  {row['group']:10s}  {row['representation']}")
        return
    if args.command == "trajectory":
        if not args.seed_one:
            from revision.trajectory import run

            print(run(refit=args.refit, jobs=args.jobs).to_string(index=False))
            return
        import revision_models as rm
        from revision import ROOT, OUT

        result = rm.run_reproduction(ROOT, OUT / "trajectory", n_jobs=args.jobs)
        print(result[["snapshot", "complete_records", "fold_mean_r2", "fold_mean_mae_pp"]])
        return
    from revision import summary

    if args.command == "archive":
        summary.archived()
    elif args.command == "summarize":
        summary.refitted()
    else:
        from revision.fit import run_group

        if args.group == "all":
            for group in [*GROUPS, "stages"]:
                run_group(group, args.jobs)
            summary.refitted()
        else:
            print(run_group(args.group, args.jobs).to_string(index=False))


if __name__ == "__main__":
    main()
