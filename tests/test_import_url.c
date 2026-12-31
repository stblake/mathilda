/*
 * test_import_url.c -- Import of URLs, Import of packages, the "Words" and
 * "Table" text formats, and ImportString (src/imageio.c, src/io/urlfetch.c,
 * src/io/texttable.c).
 *
 * The URL tests talk to an HTTP server in a child process on 127.0.0.1, so they
 * need no network; they are skipped where the curl program is missing.
 */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#if defined(__APPLE__) && !defined(_DARWIN_C_SOURCE)
#define _DARWIN_C_SOURCE 1          /* mkdtemp, INADDR_LOOPBACK under _POSIX_C_SOURCE */
#endif

#include "test_utils.h"
#include "expr.h"
#include "symtab.h"
#include "core.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifndef _WIN32
#include <arpa/inet.h>
#include <netinet/in.h>
#include <signal.h>
#include <sys/socket.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

static void test_attributes(void) {
    assert_eval_eq("Attributes[ImportString]", "{Protected}", 0);
    assert_eval_eq("Attributes[Import]", "{Protected}", 0);
}

static void test_text_formats(void) {
    assert_eval_eq("ImportString[\"abc\\r\\ndef\\r\\n\", \"Text\"] === \"abc\\ndef\"", "True", 0);
    assert_eval_eq("ImportString[\"abc\\r\\ndef\\r\\n\", \"String\"] === \"abc\\r\\ndef\\r\\n\"", "True", 0);
    assert_eval_eq("ImportString[\"\\nabc\\n\\ndef\\n\\n\", {\"Text\", \"Lines\"}] === {\"abc\", \"\", \"def\"}",
                   "True", 0);
    assert_eval_eq("ImportString[\"a, b-c don't\\n q\", \"Words\"] === {\"a,\", \"b-c\", \"don't\", \"q\"}",
                   "True", 0);
    assert_eval_eq("ImportString[\"a\\nb\\nc\", {\"Lines\", 2}] === \"b\"", "True", 0);
    assert_eval_eq("ImportString[\"a\\nb\\nc\", {\"Text\", \"Lines\", -1}] === \"c\"", "True", 0);
    assert_eval_eq("Check[ImportString[\"a\\nb\", {\"Lines\", 5}], \"msg\", Import::noelem]", "\"msg\"", 0);
    assert_eval_eq("ImportString[\"a\\n\", \"text\"] === \"a\"", "True", 0);
    assert_eval_eq("{ImportString[\"\", \"Text\"], ImportString[\"\", \"Lines\"], ImportString[\"\", \"Words\"], "
                   "ImportString[\"\", \"Table\"]} === {\"\", {}, {}, {}}", "True", 0);
    /* UTF-8, and U+0000, pass through. */
    assert_eval_eq("ToCharacterCode[ImportString[FromCharacterCode[{945, 0, 233}], \"Text\"]]",
                   "{945, 0, 233}", 0);
}

static void test_table(void) {
    assert_eval_eq("ImportString[\"a \\\"b c\\\" d\\n\", \"Table\"] === {{\"a\", \"b c\", \"d\"}}", "True", 0);
    assert_eval_eq("ImportString[\"  1   2 \\n\\n3\\n\", \"Table\"]", "{{1, 2}, {}, {3}}", 0);
    assert_eval_eq("ImportString[\"$5 1,000 -3 +4 12345678901234567890 -1,234,567\", \"Table\"]",
                   "{{5, 1000, -3, 4, 12345678901234567890, -1234567}}", 0);
    assert_eval_eq("ImportString[\"1e5 1. .5 1.5E3 1.5d-3 -.25\", \"Table\"] === "
                   "{{100000., 1., 0.5, 1500., 0.0015, -0.25}}", "True", 0);
    assert_eval_eq("ImportString[\"1/2 0x10 1- 1e 3% - . 1,00 ,5 1.2.3 True\", \"Table\"] === {{\"1/2\", "
                   "\"0x10\", \"1-\", \"1e\", \"3%\", \"-\", \".\", \"1,00\", \",5\", \"1.2.3\", \"True\"}}",
                   "True", 0);
    /* More digits than a machine number, and an exponent beyond its range. */
    assert_eval_eq("Precision[ImportString[\"1.23456789012345678901\", \"Table\"][[1, 1]]] > 19", "True", 0);
    assert_eval_eq("Log[10, ImportString[\"1e400\", \"Table\"][[1, 1]]] == 400", "True", 0);
}

static void test_format_detection(void) {
    /* Two or more lines with equally many fields are a table. */
    assert_eval_eq("ImportString[\"1 2\\n3 4\"]", "{{1, 2}, {3, 4}}", 0);
    assert_eval_eq("ImportString[\"1\\t2\\r\\n3\\t4\\r\\n\"]", "{{1, 2}, {3, 4}}", 0);
    assert_eval_eq("ImportString[\"\\n1 2\\n3 4\\n\\n\"]", "{{}, {1, 2}, {3, 4}, {}}", 0);
    assert_eval_eq("ImportString[\"abc\\ndef\\n\"] === {{\"abc\"}, {\"def\"}}", "True", 0);
    /* Everything else is text. */
    assert_eval_eq("ImportString[\"1 2\\n3 4 5\"] === \"1 2\\n3 4 5\"", "True", 0);
    assert_eval_eq("ImportString[\"1 2\\n\\n3 4\"] === \"1 2\\n\\n3 4\"", "True", 0);
    assert_eval_eq("ImportString[\"1 2 3\\n\"] === \"1 2 3\"", "True", 0);
    assert_eval_eq("ImportString[\"\"] === \"\"", "True", 0);
    assert_eval_eq("ImportString[\"BMW is a car\"] === \"BMW is a car\"", "True", 0);
    assert_eval_eq("ImportString[\"https://a.b/c d\"] === \"https://a.b/c d\"", "True", 0);
    assert_eval_eq("Normal[ImportString[\"%%MatrixMarket matrix coordinate real general\\n2 2 1\\n1 1 5.0\\n\"]] "
                   "== {{5., 0.}, {0., 0.}}", "True", 0);
}

static void test_images(void) {
    assert_eval_eq("ifn = FileNameJoin[{$TemporaryDirectory, \"mth_imp_\" <> ToString[$ProcessID] <> \".png\"}]; "
                   "Export[ifn, Image[Table[N[i j]/12, {i, 3}, {j, 4}], \"Real\"]]; "
                   "ib = Import[ifn, \"String\"]; im = Import[ifn]; DeleteFile[ifn]; "
                   "{ImageDimensions[ImportString[ib]], ImportString[ib, \"PNG\"] === im}",
                   "{{4, 3}, True}", 0);
    /* The bytes as characters 0..255 work as well. */
    assert_eval_eq("ImportString[FromCharacterCode[ToCharacterCode[\"GIF8\"]]] === \"GIF8\"", "True", 0);
    assert_eval_eq("ImageDimensions[ImportString[FromCharacterCode[{66, 77, 58, 0, 0, 0, 0, 0, 0, 0, 54, 0, 0, 0, "
                   "40, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 24, 0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, "
                   "0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 255, 200, 129, 0}]]]", "{1, 1}", 0);
}

static void test_package(void) {
    assert_eval_eq("ImportString[\"ipa = 1 + 1; ipa^2\", \"Package\"]", "4", 0);
    assert_eval_eq("ipa", "2", 0);
    assert_eval_eq("ImportString[\"\", \"Package\"]", "Null", 0);
    assert_eval_eq("Check[ImportString[\"1 +\", \"Package\"], \"msg\", Syntax::sntx]", "\"msg\"", 0);
    assert_eval_eq("Catch[ImportString[\"Throw[7]; ipb = 1\", \"Package\"]]", "7", 0);
    /* A package on disk, as Get gives it. */
    assert_eval_eq("ipf = FileNameJoin[{$TemporaryDirectory, \"mth_imp_\" <> ToString[$ProcessID] <> \".m\"}]; "
                   "Export[ipf, \"ipc = 5; ipc^2\", \"Text\"]; "
                   "ipr = {Import[ipf], Import[ipf, \"Package\"], Import[ipf, \"Text\"] === \"ipc = 5; ipc^2\", ipc}; "
                   "DeleteFile[ipf]; ipr", "{25, 25, True, 5}", 0);
    assert_eval_eq("Check[Import[\"/no/such/dir/a.m\"], \"msg\", Import::nffil]", "\"msg\"", 0);
}

static void test_bad_calls(void) {
    assert_eval_eq("Quiet[ImportString[5]]", "ImportString[5]", 0);
    assert_eval_eq("Check[ImportString[xx, \"Text\"], \"msg\", ImportString::string]", "\"msg\"", 0);
    assert_eval_eq("Check[ImportString[], \"msg\", ImportString::argt]", "\"msg\"", 0);
    assert_eval_eq("Check[ImportString[\"a\", \"Nonsense\"], \"msg\", Import::fmtnosup]", "\"msg\"", 0);
    assert_eval_eq("Quiet[ImportString[\"a\", \"Nonsense\"]]", "$Failed", 0);
    assert_eval_eq("Quiet[ImportString[\"not a png\", \"PNG\"]]", "$Failed", 0);
    assert_eval_eq("ImportString[\"a\", xx] === Unevaluated[ImportString[\"a\", xx]]", "True", 0);
}

static void test_allow_internet_variable(void) {
    assert_eval_eq("$AllowInternet", "True", 0);
    assert_eval_eq("Attributes[$AllowInternet]", "{}", 0);
    /* Refused before any program is started; data and files are unaffected. */
    assert_eval_eq("$AllowInternet = False; {$AllowInternet, "
                   "Check[Import[\"http://127.0.0.1:1/a.txt\"], \"msg\", Import::nfurl], "
                   "ImportString[\"http://127.0.0.1:1/a.txt\"], ImportString[\"1 2\\n3 4\"]}",
                   "{False, \"msg\", \"http://127.0.0.1:1/a.txt\", {{1, 2}, {3, 4}}}", 0);
    assert_eval_eq("$AllowInternet = True", "True", 0);
}

#ifndef _WIN32

/* One request per connection; the paths are the fixtures of test_urls. */
static void serve(int ls) {
    int served = 0;          /* requests, not counting those for /count */
    char count[32];
    alarm(120);              /* do not outlive a failed test */
    for (;;) {
        int c = accept(ls, NULL, NULL);
        char req[4096], path[256] = "", head[512];
        const char* status = "200 OK";
        const char* extra = "";
        const char* body = "";
        size_t n = 0;
        if (c < 0) _exit(0);
        while (n < sizeof req - 1) {
            ssize_t r = read(c, req + n, sizeof req - 1 - n);
            if (r <= 0) break;
            n += (size_t)r;
            req[n] = '\0';
            if (strstr(req, "\r\n\r\n")) break;
        }
        req[n] = '\0';
        sscanf(req, "GET %255s", path);
        if (strcmp(path, "/count") != 0) served++;
        if (strcmp(path, "/count") == 0) {
            snprintf(count, sizeof count, "%d", served);
            body = count;
        } else if (strcmp(path, "/a.txt") == 0) body = "one\r\ntwo\r\n";
        else if (strcmp(path, "/a.txt?x=1&y=[2]") == 0) body = "query";
        else if (strcmp(path, "/a%20%CE%B1.txt") == 0) body = "encoded";
        else if (strcmp(path, "/pkg.m") == 0)
            body = "BeginPackage[\"UrlPkg`\"];\nurlf::usage = \"u\";\nBegin[\"`Private`\"];\n"
                   "urlf[x_] := x^2;\nEnd[];\nEndPackage[];\nurlfile = FileNameTake[$InputFileName];\n42\n";
        else if (strcmp(path, "/page") == 0 || strcmp(path, "/") == 0) body = "1 2\n3 4\n";
        else if (strcmp(path, "/moved.txt") == 0) { status = "302 Found"; extra = "Location: /a.txt\r\n"; }
        else if (strcmp(path, "/big.txt") == 0) {
            /* Announces more than the 1 GiB limit, sends nothing. */
            snprintf(head, sizeof head, "HTTP/1.1 200 OK\r\nContent-Length: 2000000000\r\n"
                     "Connection: close\r\n\r\n");
            if (write(c, head, strlen(head)) < 0) { }
            close(c);
            continue;
        }
        else if (strcmp(path, "/tofile.txt") == 0) { status = "302 Found"; extra = "Location: file:///etc/passwd\r\n"; }
        else if (strcmp(path, "/empty.txt") == 0) body = "";
        else if (strcmp(path, "/slow.txt") == 0) sleep(20);
        else { status = "404 Not Found"; body = "urlbad = 1"; }
        snprintf(head, sizeof head, "HTTP/1.1 %s\r\n%sContent-Length: %zu\r\nConnection: close\r\n\r\n",
                 status, extra, strlen(body));
        if (write(c, head, strlen(head)) < 0 || write(c, body, strlen(body)) < 0) { }
        close(c);
    }
}

static void test_urls(void) {
    if (system("curl --version > /dev/null 2>&1") != 0) {
        printf("SKIP: URL tests (no curl program)\n");
        return;
    }
    setenv("no_proxy", "127.0.0.1", 1);
    struct sockaddr_in a;
    socklen_t al = sizeof a;
    memset(&a, 0, sizeof a);
    a.sin_family = AF_INET;
    a.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    int ls = socket(AF_INET, SOCK_STREAM, 0);
    ASSERT(ls >= 0 && bind(ls, (struct sockaddr*)&a, sizeof a) == 0 && listen(ls, 16) == 0);
    ASSERT(getsockname(ls, (struct sockaddr*)&a, &al) == 0);
    pid_t pid = fork();
    ASSERT(pid >= 0);
    if (pid == 0) serve(ls);
    close(ls);

    char set[96];
    snprintf(set, sizeof set, "u = \"http://127.0.0.1:%d\"; Length[Characters[u]] > 16", (int)ntohs(a.sin_port));
    assert_eval_eq(set, "True", 0);
    assert_eval_eq("tmpdirs := Length[FileNames[\"mathilda-*\", $TemporaryDirectory]]; tmp0 = tmpdirs;", "Null", 0);

    assert_eval_eq("Import[u <> \"/a.txt\"] === \"one\\ntwo\"", "True", 0);
    assert_eval_eq("Import[u <> \"/a.txt\", \"String\"] === \"one\\r\\ntwo\\r\\n\"", "True", 0);
    assert_eval_eq("Import[URL[u <> \"/a.txt\"], \"Lines\"] === {\"one\", \"two\"}", "True", 0);
    assert_eval_eq("Import[u <> \"/a.txt?x=1&y=[2]\"] === \"query\"", "True", 0);
    assert_eval_eq("Import[u <> \"/a \" <> FromCharacterCode[945] <> \".txt\"] === \"encoded\"", "True", 0);
    assert_eval_eq("Import[u <> \"/moved.txt\"] === \"one\\ntwo\"", "True", 0);
    assert_eval_eq("Import[u <> \"/empty.txt\"] === \"\"", "True", 0);
    /* No extension: told from the contents, never a table. */
    assert_eval_eq("Import[u <> \"/page\"] === \"1 2\\n3 4\"", "True", 0);
    assert_eval_eq("Import[u] === \"1 2\\n3 4\"", "True", 0);
    assert_eval_eq("Import[u <> \"/page\", \"Table\"]", "{{1, 2}, {3, 4}}", 0);

    /* A .m URL is executed, and leaves its definitions; "Text" only reads it. */
    assert_eval_eq("StringTake[Import[u <> \"/pkg.m\", \"Text\"], 12] === \"BeginPackage\"", "True", 0);
    assert_eval_eq("MemberQ[$ContextPath, \"UrlPkg`\"]", "False", 0);
    assert_eval_eq("Import[u <> \"/pkg.m\"]", "42", 0);
    assert_eval_eq("{UrlPkg`urlf[7], First[$ContextPath] === \"UrlPkg`\", $Context === \"Global`\", "
                   "urlfile === \"pkg.m\"}", "{49, True, True, True}", 0);

    /* ImportString never fetches: a URL string is the data itself, with or
     * without a format, and URL["..."] is not a string. The server sees no
     * request. */
    assert_eval_eq("n0 = ToExpression[Import[u <> \"/count\"]]; IntegerQ[n0]", "True", 0);
    assert_eval_eq("{ImportString[u <> \"/a.txt\"], ImportString[u <> \"/a.txt\", \"String\"], "
                   "ImportString[u <> \"/a.txt\", \"Text\"], ImportString[u <> \"/pkg.m\"], "
                   "ImportString[u <> \"/pkg.m\", \"Text\"]} === "
                   "{u <> \"/a.txt\", u <> \"/a.txt\", u <> \"/a.txt\", u <> \"/pkg.m\", u <> \"/pkg.m\"}",
                   "True", 0);
    assert_eval_eq("Check[ImportString[URL[u <> \"/a.txt\"], \"Words\"], \"msg\", ImportString::string]",
                   "\"msg\"", 0);
    assert_eval_eq("Head[Quiet[ImportString[URL[u <> \"/a.txt\"]]]]", "ImportString", 0);
    assert_eval_eq("ToExpression[Import[u <> \"/count\"]] - n0", "0", 0);
    /* Import of a URL leaves the caller's expression alone. */
    assert_eval_eq("ic = Hold[Import[u <> \"/a.txt\", \"Lines\"]]; ReleaseHold[ic]; "
                   "ic === Hold[Import[u <> \"/a.txt\", \"Lines\"]]", "True", 0);
    assert_eval_eq("iu = u <> \"/page\"; {Import[iu], iu === u <> \"/page\"}", "{\"1 2\\n3 4\", True}", 0);

    /* $AllowInternet, assigned, in a Block, and restored when one is left early. */
    assert_eval_eq("ok := Quiet[Import[u <> \"/a.txt\"]] === \"one\\ntwo\"; ok", "True", 0);
    assert_eval_eq("$AllowInternet = False; {ok, Block[{$AllowInternet = True}, ok], ok}",
                   "{False, True, False}", 0);
    assert_eval_eq("$AllowInternet = 5; {ok, Clear[$AllowInternet]; ok}", "{False, False}", 0);
    assert_eval_eq("$AllowInternet = True; {ok, Block[{$AllowInternet = False}, ok], ok}",
                   "{True, False, True}", 0);
    assert_eval_eq("{Catch[Block[{$AllowInternet = False}, Throw[ok]]], ok}", "{False, True}", 0);
    assert_eval_eq("{TimeConstrained[Block[{$AllowInternet = False}, While[True]], 0.2], ok}",
                   "{$Aborted, True}", 0);
    assert_eval_eq("Block[{$AllowInternet = False}, Quiet[Import[u <> \"/moved.txt\"]]]", "$Failed", 0);

    /* Failures: an error page is not imported (or executed). */
    assert_eval_eq("Check[Import[u <> \"/none.m\"], \"msg\", Import::nfurl]", "\"msg\"", 0);
    assert_eval_eq("{Quiet[Import[u <> \"/none.m\"]], ValueQ[urlbad]}", "{$Failed, False}", 0);
    assert_eval_eq("Quiet[Import[u <> \"/tofile.txt\"]]", "$Failed", 0);
    /* Over the size limit; credentials are not shown in the message. */
    assert_eval_eq("Check[Import[u <> \"/big.txt\"], \"msg\", Import::nfurl]", "\"msg\"", 0);
    {
        /* What the message prints, on standard error. */
        char log[512], buf[4096];
        const char* t = getenv("TMPDIR");
        snprintf(log, sizeof log, "%s/stderr.txt", t);
        fflush(stderr);
        int saved = dup(2);
        FILE* lf = fopen(log, "wb");
        ASSERT(saved >= 0 && lf != NULL);
        dup2(fileno(lf), 2);
        assert_eval_eq("Import[StringReplace[u, \"//\" -> \"//usr:secretpw@\"] <> \"/none.txt\"]",
                       "$Failed", 0);
        fflush(stderr);
        dup2(saved, 2);
        close(saved);
        fclose(lf);
        lf = fopen(log, "rb");
        ASSERT(lf != NULL);
        size_t n = fread(buf, 1, sizeof buf - 1, lf);
        buf[n] = '\0';
        fclose(lf);
        remove(log);
        ASSERT(strstr(buf, "Import::nfurl") != NULL);
        ASSERT(strstr(buf, "127.0.0.1") != NULL);
        ASSERT(strstr(buf, "secretpw") == NULL && strstr(buf, "usr") == NULL);
    }
    assert_eval_eq("Quiet[Import[u <> \"/a.txt\", \"Nonsense\"]]", "$Failed", 0);
    assert_eval_eq("First[AbsoluteTiming[ssr = TimeConstrained[Import[u <> \"/slow.txt\"], 1]]] < 10", "True", 0);
    assert_eval_eq("ssr", "$Aborted", 0);
    assert_eval_eq("tmpdirs - tmp0", "0", 0);

    kill(pid, SIGKILL);
    waitpid(pid, NULL, 0);
    assert_eval_eq("Quiet[Import[u <> \"/a.txt\"]]", "$Failed", 0);

    /* Without curl the message says so. */
    char* path = strdup(getenv("PATH"));
    setenv("PATH", "/nonexistent", 1);
    assert_eval_eq("Check[Import[u <> \"/a.txt\"], \"msg\", Import::nocurl]", "\"msg\"", 0);
    setenv("PATH", path, 1);
    free(path);
}

#endif

int main(void) {
#ifndef _WIN32
    /* A private $TemporaryDirectory, so that counting the "mathilda-*"
     * folders left behind is not disturbed by other tests running at once. */
    static char tmp[512];
    const char* t = getenv("TMPDIR");
    snprintf(tmp, sizeof tmp, "%s/mth_import_url_XXXXXX", t && *t ? t : "/tmp");
    if (!mkdtemp(tmp)) { perror("mkdtemp"); return 1; }
    setenv("TMPDIR", tmp, 1);
#endif
    symtab_init();
    core_init();
    TEST(test_attributes);
    TEST(test_text_formats);
    TEST(test_table);
    TEST(test_format_detection);
    TEST(test_images);
    TEST(test_package);
    TEST(test_bad_calls);
    TEST(test_allow_internet_variable);
#ifndef _WIN32
    TEST(test_urls);
#endif
#ifndef _WIN32
    ASSERT(rmdir(tmp) == 0);                 /* every temporary file was deleted */
#endif
    printf("All import_url tests passed!\n");
    return 0;
}
