import sys

from artemis.io.argparser import parse


def main():
    args = parse()

    try:
        args.func(args)
    except Exception as error:
        if args.verb:
            raise
        print("Error:", error, file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
    sys.exit(0)
