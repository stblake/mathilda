/*
 * test_process.c -- Run and RunProcess (src/io/process.c).
 *
 * Expected values are what Wolfram 16.0 on Linux gives, except where a comment
 * says "difference"; those are listed in docs/spec/builtins/file-io.md.  The
 * programs used (sh, cat, pwd, env, sleep, printf) are in every POSIX host.
 */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif

#include "test_utils.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"
#include "io/process.h"

#include <stdio.h>
#include <stdlib.h>
#ifndef _WIN32
#include <fcntl.h>
#include <unistd.h>
#endif

static void test_attributes_and_options(void) {
    assert_eval_eq("Attributes[Run]", "{Protected}", 0);
    assert_eval_eq("Attributes[RunProcess]", "{Protected, ReadProtected}", 0);
    assert_eval_eq("Attributes[{ProcessDirectory, ProcessEnvironment}]", "{{}, {}}", 0);
    assert_eval_eq("Options[RunProcess]",
                   "{ProcessDirectory -> Inherited, ProcessEnvironment -> Inherited}", 0);
    assert_eval_eq("Options[Run]", "{}", 0);
}

#ifndef _WIN32

static void test_run(void) {
    /* The status is system()'s: 256 times the exit code, or the signal number. */
    assert_eval_eq("{Run[\"exit 0\"], Run[\"exit 1\"], Run[\"exit 3\"]}", "{0, 256, 768}", 0);
    assert_eval_eq("Run[\"kill -9 $$\"]", "9", 0);
    assert_eval_eq("Run[\"\"]", "0", 0);
    /* Several arguments: their OutputForm, joined by spaces. */
    assert_eval_eq("Run[exit, 1 + 1]", "512", 0);
    /* It is a shell: redirections work, and the command runs once per call. */
    assert_eval_eq("rpf = FileNameJoin[{$TemporaryDirectory, "
                   "\"mth_run_\" <> ToString[$ProcessID] <> \".txt\"}]; "
                   "Do[Run[\"echo line >> '\" <> rpf <> \"'\"], {3}]; "
                   "rpn = Length[Import[rpf, \"Lines\"]]; DeleteFile[rpf]; rpn", "3", 0);
    assert_eval_eq("Quiet[Run[]]", "Run[]", 0);
    assert_eval_eq("Check[Run[], \"msg\", Run::argm]", "\"msg\"", 0);
}

static void test_run_private_stdin(void) {
    /* With a protocol on standard input, a command sees end of file instead. */
    int p[2];
    ASSERT(pipe(p) == 0);
    ASSERT(write(p[1], "protocol\n", 9) == 9);
    int saved = dup(0);
    dup2(p[0], 0);
    process_set_private_stdin(true);
    assert_eval_eq("Run[\"cat > /dev/null\"]", "0", 0);
    process_set_private_stdin(false);
    char buf[16];
    ASSERT(read(0, buf, sizeof buf) == 9);      /* still there, and fd 0 restored */
    if (saved >= 0) { dup2(saved, 0); close(saved); }
    close(p[0]);
    close(p[1]);
}

static void test_result_shapes(void) {
    assert_eval_eq("RunProcess[{\"echo\", \"hello\"}] === <|\"ExitCode\" -> 0, "
                   "\"StandardOutput\" -> \"hello\\n\", \"StandardError\" -> \"\"|>", "True", 0);
    assert_eval_eq("RunProcess[\"echo\", All] === RunProcess[\"echo\"]", "True", 0);
    assert_eval_eq("RunProcess[{\"sh\", \"-c\", \"exit 3\"}, \"ExitCode\"]", "3", 0);
    assert_eval_eq("RunProcess[{\"sh\", \"-c\", \"echo oops >&2\"}, \"StandardError\"]",
                   "\"oops\\n\"", 0);
    /* Death by signal n is 128 + n, as a shell reports it. */
    assert_eval_eq("RunProcess[{\"sh\", \"-c\", \"kill -9 $$\"}, \"ExitCode\"]", "137", 0);
    /* 127 from a program that ran is not "not found". */
    assert_eval_eq("Check[RunProcess[{\"sh\", \"-c\", \"exit 127\"}, \"ExitCode\"], \"msg\"]", "127", 0);
}

static void test_arguments(void) {
    /* OutputForm of each argument, one word each, and no shell expansion. */
    assert_eval_eq("RunProcess[{\"printf\", \"[%s]\", 3, x^2, \"a b\", {1, 2}, \"*\", \"~\", \"$HOME\"}, "
                   "\"StandardOutput\"]", "\"[3][x^2][a b][{1, 2}][*][~][$HOME]\"", 0);
    assert_eval_eq("StringQ[RunProcess[File[\"/bin/pwd\"], \"StandardOutput\"]]", "True", 0);
}

static void test_input(void) {
    assert_eval_eq("RunProcess[{\"tr\", \"a-z\", \"A-Z\"}, \"StandardOutput\", \"shout\"]", "\"SHOUT\"", 0);
    assert_eval_eq("RunProcess[\"cat\", \"StandardOutput\", {1, \"a\"}]", "\"{1, a}\"", 0);
    /* Difference: without input the program reads an empty one (the reference
     * leaves the pipe open, and cat never ends). */
    assert_eval_eq("RunProcess[\"cat\", \"StandardOutput\"]", "\"\"", 0);
    /* More than any pipe holds, in both directions at once, and on both outputs. */
    assert_eval_eq("rps = StringRepeat[\"0123456789\", 200000]; "
                   "RunProcess[\"cat\", \"StandardOutput\", rps] === rps", "True", 0);
    assert_eval_eq("StringLength /@ Rest[Values[RunProcess["
                   "{\"sh\", \"-c\", \"tee /dev/stderr\"}, All, rps]]]", "{2000000, 2000000}", 0);
    /* A program that never reads its input: no SIGPIPE, no failure. */
    assert_eval_eq("RunProcess[\"true\", \"ExitCode\", rps]", "0", 0);
    /* UTF-8 and U+0000 survive both ways. */
    assert_eval_eq("rpz = \"caf\\[EAcute]\" <> FromCharacterCode[{97, 0, 98}]; "
                   "RunProcess[\"cat\", \"StandardOutput\", rpz] === rpz", "True", 0);
    assert_eval_eq("ToCharacterCode[RunProcess[{\"printf\", \"a\\\\0b\"}, \"StandardOutput\"]]",
                   "{97, 0, 98}", 0);
}

static void test_directory(void) {
    assert_eval_eq("RunProcess[\"pwd\", \"StandardOutput\", ProcessDirectory -> \"/\"]", "\"/\\n\"", 0);
    assert_eval_eq("RunProcess[\"pwd\", ProcessDirectory -> \"/\"][\"StandardOutput\"]", "\"/\\n\"", 0);
    assert_eval_eq("RunProcess[\"pwd\", \"StandardOutput\", {ProcessDirectory -> \"/\"}]", "\"/\\n\"", 0);
    assert_eval_eq("rpd = Directory[]; SetDirectory[\"/\"]; "
                   "rpo = RunProcess[\"pwd\", \"StandardOutput\"]; ResetDirectory[]; "
                   "{rpo, Directory[] === rpd}", "{\"/\\n\", True}", 0);
    assert_eval_eq("Quiet[RunProcess[\"pwd\", ProcessDirectory -> \"/no/such/dir\"]]", "$Failed", 0);
    assert_eval_eq("Check[RunProcess[\"pwd\", ProcessDirectory -> \"/no/such/dir\"], \"msg\", "
                   "RunProcess::nodir]", "\"msg\"", 0);
    assert_eval_eq("Check[RunProcess[\"pwd\", ProcessDirectory -> 3], \"msg\", RunProcess::nodir]",
                   "\"msg\"", 0);
    assert_eval_eq("SetOptions[RunProcess, ProcessDirectory -> \"/\"]; "
                   "rpo = RunProcess[\"pwd\", \"StandardOutput\"]; "
                   "SetOptions[RunProcess, ProcessDirectory -> Inherited]; rpo", "\"/\\n\"", 0);
}

static void test_environment(void) {
    /* The given variables replace the environment outright. */
    assert_eval_eq("rpe = First[Select[{\"/usr/bin/env\", \"/bin/env\"}, FileExistsQ]]; "
                   "RunProcess[rpe, \"StandardOutput\", ProcessEnvironment -> <|\"A\" -> \"hi\"|>]",
                   "\"A=hi\\n\"", 0);
    assert_eval_eq("RunProcess[rpe, \"StandardOutput\", ProcessEnvironment -> {\"A\" -> \"1\", \"A\" -> \"2\"}]",
                   "\"A=2\\n\"", 0);
    assert_eval_eq("RunProcess[rpe, \"StandardOutput\", ProcessEnvironment -> <||>]", "\"\"", 0);
    /* PATH included: the program is searched on the new one. */
    assert_eval_eq("Check[RunProcess[\"env\", ProcessEnvironment -> <|\"A\" -> \"hi\"|>], \"msg\", "
                   "RunProcess::pnfd]", "\"msg\"", 0);
    assert_eval_eq("RunProcess[\"env\", \"StandardOutput\", "
                   "ProcessEnvironment -> <|\"PATH\" -> \"/nowhere:/bin:/usr/bin\"|>]",
                   "\"PATH=/nowhere:/bin:/usr/bin\\n\"", 0);
    assert_eval_eq("Check[RunProcess[rpe, ProcessEnvironment -> 3], \"msg\", RunProcess::invldenv]",
                   "\"msg\"", 0);
    assert_eval_eq("Quiet[RunProcess[rpe, ProcessEnvironment -> <|\"A\" -> 3|>]]", "$Failed", 0);
}

static void test_failures(void) {
    assert_eval_eq("Quiet[RunProcess[\"no-such-program-anywhere\", \"ExitCode\"]]", "$Failed", 0);
    assert_eval_eq("Check[RunProcess[\"no-such-program-anywhere\"], \"msg\", RunProcess::pnfd]", "\"msg\"", 0);
    assert_eval_eq("Check[RunProcess[\"/tmp\"], \"msg\", RunProcess::pnfd]", "\"msg\"", 0);
    assert_eval_eq("Check[RunProcess[\"/etc/passwd\"], \"msg\", RunProcess::pnfd]", "\"msg\"", 0);
    assert_eval_eq("Check[RunProcess[\"echo hi\"], \"msg\", RunProcess::pnfds]", "\"msg\"", 0);
    assert_eval_eq("Check[RunProcess[{3}], \"msg\", RunProcess::invsys1]", "\"msg\"", 0);
    assert_eval_eq("Quiet[{RunProcess[{3}], RunProcess[{}], RunProcess[\"\"]}]",
                   "{$Failed, $Failed, $Failed}", 0);
    /* Calls that are not understood stay as entered, and run nothing. */
    assert_eval_eq("RunProcess[3]", "RunProcess[3]", 0);
    assert_eval_eq("RunProcess[\"pwd\", foo]", "RunProcess[\"pwd\", foo]", 0);
    assert_eval_eq("Check[RunProcess[\"pwd\", \"Foo\"], \"msg\", RunProcess::optvp]", "\"msg\"", 0);
    assert_eval_eq("Check[RunProcess[], \"msg\", RunProcess::argb]", "\"msg\"", 0);
    assert_eval_eq("Check[RunProcess[\"pwd\", foo -> 1], \"msg\"]", "\"msg\"", 0);
}

static void test_timeout(void) {
    /* The program is killed at the deadline, not waited for. */
    assert_eval_eq("rpt = AbsoluteTiming[TimeConstrained[RunProcess[{\"sleep\", \"30\"}], 0.3]]; "
                   "{rpt[[2]], rpt[[1]] < 10}", "{$Aborted, True}", 0);
    /* Also one that has closed its outputs, and one that floods them. */
    assert_eval_eq("TimeConstrained[RunProcess[{\"sh\", \"-c\", \"exec sleep 30 >&- 2>&-\"}], 0.3]",
                   "$Aborted", 0);
    assert_eval_eq("TimeConstrained[RunProcess[\"yes\"], 0.1, late]", "late", 0);
    assert_eval_eq("RunProcess[{\"echo\", \"after\"}, \"StandardOutput\"]", "\"after\\n\"", 0);
}

static int lowest_free_fd(void) {
    int fd = dup(1);
    close(fd);
    return fd;
}

static void test_no_descriptor_leak(void) {
    int before = lowest_free_fd();
    assert_eval_eq("Quiet[Do[RunProcess[\"true\"]; RunProcess[\"no-such-program-anywhere\"]; "
                   "RunProcess[\"cat\", All, \"x\"]; RunProcess[\"pwd\", ProcessDirectory -> \"/no/dir\"], "
                   "{20}]]; TimeConstrained[RunProcess[{\"sleep\", \"30\"}], 0.1]", "$Aborted", 0);
    ASSERT(lowest_free_fd() == before);
}

#endif /* !_WIN32 */

int main(void) {
    symtab_init();
    core_init();

    TEST(test_attributes_and_options);
#ifndef _WIN32
    TEST(test_run);
    TEST(test_run_private_stdin);
    TEST(test_result_shapes);
    TEST(test_arguments);
    TEST(test_input);
    TEST(test_directory);
    TEST(test_environment);
    TEST(test_failures);
    TEST(test_timeout);
    TEST(test_no_descriptor_leak);
#endif

    printf("All tests passed!\n");
    return 0;
}
