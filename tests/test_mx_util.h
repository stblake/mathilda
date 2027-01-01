/* test_mx_util.h -- helpers shared by mx_tests and mx_adversarial_tests. */
#ifndef MATHILDA_TEST_MX_UTIL_H
#define MATHILDA_TEST_MX_UTIL_H

#include "core.h"
#include "eval.h"
#include "expr.h"
#include "parse.h"
#include "print.h"
#include "symtab.h"
#include "sciio/mx_format.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int checks = 0, failures = 0;

static void check(bool ok, const char* what, int line)
{
    checks++;
    if (!ok) { failures++; printf("FAIL line %d: %s\n", line, what); }
}
#define CHECK(c) check((c), #c, __LINE__)

static Expr* run(const char* src)
{
    Expr* p = parse_expression(src);
    Expr* r;
    if (!p) { printf("parse failed: %s\n", src); return NULL; }
    r = evaluate(p);
    expr_free(p);
    return r;
}

/* Encode without evaluating. */
static MxBuf encode(const Expr* e, int codec)
{
    MxBuf b;
    MxSink out;
    MxError err;
    memset(&b, 0, sizeof b);
    out.f = NULL;
    out.mem = &b;
    if (!mx_encode(e, MX_KIND_EXPR, codec, -1, &out, &err)) mx_buf_free(&b);
    return b;
}

static Expr* decode(const uint8_t* p, size_t n, MxError* err)
{
    MxSource in;
    int kind;
    memset(&in, 0, sizeof in);
    in.p = p;
    in.size = n;
    return mx_decode(&in, &kind, err);
}

#endif
