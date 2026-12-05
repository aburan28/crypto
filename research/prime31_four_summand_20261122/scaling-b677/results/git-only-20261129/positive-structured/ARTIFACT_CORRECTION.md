# Command-record whitespace correction

After the immutable result commit, `git diff --check` identified one trailing
space emitted by the command recorder. This follow-up removes only that final
delimiter from `command.txt`, updates its summary and manifest hashes, and fixes
the recorder before the next call. The executed argv, timestamps, binary,
source manifest, stdout, stderr, resource record, input, and result are
unchanged. The original byte is retained in the preceding Git commit.
