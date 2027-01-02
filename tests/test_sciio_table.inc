/* test_sciio_table.inc -- CSV, TSV and XLSX import (src/sciio/sciio_csv.c,
 * sciio_xlsx.c); included by test_sciio.c.
 *
 * Workbooks are written here from their XML parts as uncompressed ZIP archives,
 * so each check shows the markup it is about; k_deflated is one small compressed
 * archive, a 4 x 4 multiplication table.
 */
static const unsigned char k_deflated[] = {
    0x50,0x4b,0x03,0x04,0x14,0x00,0x00,0x00,0x08,0x00,0x00,0x00,0x21,0x5c,0x29,0xff,0x97,0xe2,
    0x87,0x00,0x00,0x00,0xed,0x00,0x00,0x00,0x0b,0x00,0x00,0x00,0x5f,0x72,0x65,0x6c,0x73,0x2f,
    0x2e,0x72,0x65,0x6c,0x73,0x8d,0xcf,0x3b,0x0e,0xc2,0x30,0x10,0x04,0xd0,0xab,0x58,0x3e,0x40,
    0x36,0xa2,0xa0,0x40,0x8e,0x2b,0x1a,0x5a,0xc4,0x05,0x16,0xb3,0xfe,0x28,0xb1,0xd7,0xb2,0x1d,
    0x11,0x6e,0x8f,0xcb,0x80,0x28,0x28,0x47,0x33,0x7a,0xd2,0xa8,0x2b,0x2d,0xd8,0x02,0xa7,0xea,
    0x43,0xae,0x62,0x8b,0x4b,0xaa,0x93,0xf4,0xad,0xe5,0x13,0x40,0x35,0x9e,0x22,0xd6,0x81,0x33,
    0xa5,0xde,0x58,0x2e,0x11,0x5b,0x8f,0xc5,0x41,0x46,0x33,0xa3,0x23,0x38,0x8c,0xe3,0x11,0xca,
    0xde,0x90,0x5a,0xed,0x4d,0x71,0x79,0x4c,0x12,0xa5,0xb8,0xbd,0x32,0xfd,0x03,0xb3,0xb5,0xc1,
    0xd0,0x99,0xcd,0x1a,0x29,0xb5,0x1f,0xfe,0xd7,0xa2,0xcb,0x58,0x1c,0xb5,0x49,0x6e,0x0b,0x3c,
    0xb9,0xcc,0x77,0xe6,0x79,0xe8,0xa8,0x04,0xad,0xe0,0xe3,0x9d,0x7e,0x03,0x50,0x4b,0x03,0x04,
    0x14,0x00,0x00,0x00,0x08,0x00,0x00,0x00,0x21,0x5c,0x67,0xa2,0x4f,0x4a,0x8c,0x00,0x00,0x00,
    0xdc,0x00,0x00,0x00,0x0f,0x00,0x00,0x00,0x78,0x6c,0x2f,0x77,0x6f,0x72,0x6b,0x62,0x6f,0x6f,
    0x6b,0x2e,0x78,0x6d,0x6c,0x8d,0x8f,0x31,0x0e,0x83,0x30,0x0c,0x45,0xaf,0x12,0xf9,0x00,0x35,
    0xed,0xd0,0x01,0x01,0x53,0x97,0xce,0x3d,0x41,0x00,0xd3,0x44,0xe0,0x38,0xb2,0x53,0xb5,0xc7,
    0x2f,0x82,0xb2,0x77,0xb2,0x9f,0xfe,0xd7,0xb3,0xdc,0xbc,0x45,0xe7,0x5e,0x64,0x76,0x1f,0x5e,
    0x92,0xb5,0x10,0x4a,0xc9,0x35,0xa2,0x0d,0x81,0xd8,0xdb,0x49,0x32,0xa5,0x35,0x99,0x44,0xd9,
    0x97,0x15,0xf5,0x89,0x96,0x95,0xfc,0x68,0x81,0xa8,0xf0,0x82,0x97,0xaa,0xba,0x22,0xfb,0x98,
    0x60,0x37,0xd4,0xfa,0x8f,0x43,0xa6,0x29,0x0e,0x74,0x93,0xe1,0xc5,0x94,0xca,0x2e,0x51,0x5a,
    0x7c,0x89,0x92,0x2c,0xc4,0x6c,0xd0,0x35,0xdb,0x05,0xfb,0x4d,0x97,0x3c,0x53,0x0b,0x0f,0x70,
    0x1b,0xde,0xc7,0x16,0xce,0xe0,0xb4,0x8e,0xeb,0xd2,0x03,0x76,0x0d,0x1e,0x75,0x3c,0x3e,0xea,
    0xbe,0x50,0x4b,0x03,0x04,0x14,0x00,0x00,0x00,0x08,0x00,0x00,0x00,0x21,0x5c,0x37,0xe1,0xee,
    0x7c,0x8d,0x00,0x00,0x00,0xf2,0x00,0x00,0x00,0x1a,0x00,0x00,0x00,0x78,0x6c,0x2f,0x5f,0x72,
    0x65,0x6c,0x73,0x2f,0x77,0x6f,0x72,0x6b,0x62,0x6f,0x6f,0x6b,0x2e,0x78,0x6d,0x6c,0x2e,0x72,
    0x65,0x6c,0x73,0x8d,0xcf,0x3d,0x0e,0xc2,0x30,0x0c,0x05,0xe0,0xab,0x44,0x39,0x40,0x5d,0x18,
    0x18,0x50,0xd2,0x89,0x85,0x15,0xf5,0x02,0x21,0xb8,0x4d,0xd4,0xfc,0x29,0x36,0xa2,0xdc,0x9e,
    0x88,0x85,0x22,0x31,0x30,0x59,0xef,0x3d,0xe9,0x93,0xac,0x2e,0x18,0x0c,0xfb,0x9c,0xc8,0xf9,
    0x42,0x62,0x8d,0x21,0x91,0x96,0x8e,0xb9,0x1c,0x01,0xc8,0x3a,0x8c,0x86,0xba,0x5c,0x30,0xb5,
    0x65,0xca,0x35,0x1a,0x6e,0xb1,0xce,0x50,0x8c,0x5d,0xcc,0x8c,0xb0,0xef,0xfb,0x03,0xd4,0xad,
    0x21,0x07,0xb5,0x35,0xc5,0xf9,0xa6,0xe5,0x55,0x8a,0xf1,0x59,0xf0,0x1f,0x38,0x4f,0x93,0xb7,
    0x78,0xca,0xf6,0x1e,0x31,0xf1,0x0f,0x1f,0x1e,0xb9,0x2e,0xe4,0x10,0xb9,0xa1,0xa6,0xce,0xc8,
    0x5a,0xc2,0x1a,0x3e,0x35,0xc1,0xfb,0xec,0xba,0x26,0x4b,0x18,0x14,0x7c,0xbd,0x38,0xbc,0x00,
    0x50,0x4b,0x03,0x04,0x14,0x00,0x00,0x00,0x08,0x00,0x00,0x00,0x21,0x5c,0x9c,0xc4,0xbb,0xc2,
    0xbd,0x00,0x00,0x00,0x17,0x02,0x00,0x00,0x18,0x00,0x00,0x00,0x78,0x6c,0x2f,0x77,0x6f,0x72,
    0x6b,0x73,0x68,0x65,0x65,0x74,0x73,0x2f,0x73,0x68,0x65,0x65,0x74,0x31,0x2e,0x78,0x6d,0x6c,
    0x6d,0x92,0xe1,0x0a,0x83,0x20,0x14,0x46,0x5f,0x25,0x7a,0x80,0xdd,0x32,0x89,0x6d,0x38,0x61,
    0xd5,0x8b,0x48,0x73,0x6b,0x2c,0x33,0x54,0x6a,0x8f,0xbf,0xea,0x86,0x2c,0xf1,0xdf,0xf5,0xc8,
    0xfd,0xce,0x07,0xca,0x66,0x6d,0x3e,0xb6,0x93,0xd2,0x25,0x5f,0xd5,0x0f,0xf6,0x96,0x76,0xce,
    0x8d,0x57,0x00,0xdb,0x76,0x52,0x09,0x7b,0xd2,0xa3,0x1c,0x96,0x9b,0xa7,0x36,0x4a,0xb8,0xe5,
    0x68,0x5e,0x60,0x47,0x23,0xc5,0x63,0x5b,0x52,0x3d,0x90,0x2c,0x2b,0x41,0x89,0xf7,0x90,0x72,
    0xb6,0xb1,0x46,0x38,0xc1,0x99,0xd1,0x73,0x62,0x6e,0x69,0xbe,0xd0,0x76,0x1d,0xee,0xeb,0x34,
    0xf1,0x9c,0xc1,0xc4,0x19,0xb4,0x3b,0xad,0x90,0x92,0x23,0xad,0x91,0x16,0x47,0xda,0x20,0xa5,
    0x9e,0xc2,0xe2,0xf0,0x22,0xe2,0x45,0x24,0x16,0x59,0x91,0x60,0x19,0x45,0x48,0xcb,0x40,0x84,
    0xf4,0x1c,0x17,0x15,0x5e,0x54,0xc4,0x5a,0x56,0x45,0x2c,0xb2,0x46,0x7a,0x09,0x44,0x48,0x73,
    0x12,0x37,0x51,0x6f,0xa2,0xb1,0xf2,0x15,0x0d,0x6a,0xa2,0x89,0x86,0x99,0xa8,0xda,0x71,0x19,
    0xa8,0xe0,0xef,0xc9,0xc0,0xff,0x05,0xfe,0x03,0x50,0x4b,0x01,0x02,0x14,0x03,0x14,0x00,0x00,
    0x00,0x08,0x00,0x00,0x00,0x21,0x5c,0x29,0xff,0x97,0xe2,0x87,0x00,0x00,0x00,0xed,0x00,0x00,
    0x00,0x0b,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x80,0x01,0x00,0x00,0x00,
    0x00,0x5f,0x72,0x65,0x6c,0x73,0x2f,0x2e,0x72,0x65,0x6c,0x73,0x50,0x4b,0x01,0x02,0x14,0x03,
    0x14,0x00,0x00,0x00,0x08,0x00,0x00,0x00,0x21,0x5c,0x67,0xa2,0x4f,0x4a,0x8c,0x00,0x00,0x00,
    0xdc,0x00,0x00,0x00,0x0f,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x00,0x80,0x01,
    0xb0,0x00,0x00,0x00,0x78,0x6c,0x2f,0x77,0x6f,0x72,0x6b,0x62,0x6f,0x6f,0x6b,0x2e,0x78,0x6d,
    0x6c,0x50,0x4b,0x01,0x02,0x14,0x03,0x14,0x00,0x00,0x00,0x08,0x00,0x00,0x00,0x21,0x5c,0x37,
    0xe1,0xee,0x7c,0x8d,0x00,0x00,0x00,0xf2,0x00,0x00,0x00,0x1a,0x00,0x00,0x00,0x00,0x00,0x00,
    0x00,0x00,0x00,0x00,0x00,0x80,0x01,0x69,0x01,0x00,0x00,0x78,0x6c,0x2f,0x5f,0x72,0x65,0x6c,
    0x73,0x2f,0x77,0x6f,0x72,0x6b,0x62,0x6f,0x6f,0x6b,0x2e,0x78,0x6d,0x6c,0x2e,0x72,0x65,0x6c,
    0x73,0x50,0x4b,0x01,0x02,0x14,0x03,0x14,0x00,0x00,0x00,0x08,0x00,0x00,0x00,0x21,0x5c,0x9c,
    0xc4,0xbb,0xc2,0xbd,0x00,0x00,0x00,0x17,0x02,0x00,0x00,0x18,0x00,0x00,0x00,0x00,0x00,0x00,
    0x00,0x00,0x00,0x00,0x00,0x80,0x01,0x2e,0x02,0x00,0x00,0x78,0x6c,0x2f,0x77,0x6f,0x72,0x6b,
    0x73,0x68,0x65,0x65,0x74,0x73,0x2f,0x73,0x68,0x65,0x65,0x74,0x31,0x2e,0x78,0x6d,0x6c,0x50,
    0x4b,0x05,0x06,0x00,0x00,0x00,0x00,0x04,0x00,0x04,0x00,0x04,0x01,0x00,0x00,0x21,0x03,0x00,
    0x00,0x00,0x00
};

/* `text` as CSV with options `opts` ("" or ", ...") is `want`. */
static void csv_is(const char* text, const char* opts, const char* want, int line)
{
    char in[1024];
    write_file("t.csv", text, strlen(text));
    snprintf(in, sizeof in, "Import[\"$Dt.csv\"%s]", opts);
    sciio_check_is(in, want, __FILE__, line);
}
#define CSV_IS(text, opts, want) csv_is(text, opts, want, __LINE__)
#define NA "Missing[\"NotAvailable\"]"

static void csv_tests(void)
{
    /* quoting, line ends, blank lines */
    CSV_IS("name,x,y\nfoo,1,2.5\nbar,-3,1e3\n", "", "{{\"name\", \"x\", \"y\"}, {\"foo\", 1, 2.5}, {\"bar\", -3, 1000.0}}");
    CSV_IS("a,\"b\"\"c\"\n", "", "{{\"a\", \"b\\\"c\"}}");
    CSV_IS("\"a,b\",\"c\nd\"\r\ne,f", "", "{{\"a,b\", \"c\\nd\"}, {\"e\", \"f\"}}");
    CSV_IS("a,\"x\"y,z", "", "{{\"a\", \"x\\\"y,z\"}}");
    CSV_IS("1,\"abc\n2,3\n", "", "{{1, \"abc\\n2,3\\n\"}}");
    CSV_IS("1,2\r3,4\r", "", "{{1, 2}, {3, 4}}");
    CSV_IS("1,2\n\n  \n3,4\n\n", "", "{{1, 2}, {3, 4}}");
    CSV_IS("", "", "{{}}");
    CSV_IS("\n", "", "{}");
    CSV_IS("1,2,\n", "", "{{1, 2, " NA "}}");
    CSV_IS("a,b|c\n", ", \"FieldSeparators\" -> {\"|\", \",\"}", "{{\"a\", \"b\", \"c\"}}");
    CSV_IS("'a,b',c\n", ", \"TextDelimiters\" -> \"'\"", "{{\"a,b\", \"c\"}}");
    CSV_IS("\"a\",b\n", ", \"TextDelimiters\" -> None", "{{\"\\\"a\\\"\", \"b\"}}");

    /* one type per column */
    CSV_IS("1\n2.5\n3", "", "{{1.0}, {2.5}, {3.0}}");
    CSV_IS("a,b\n1,2\nx,3", "", "{{\"a\", \"b\"}, {\"1\", 2}, {\"x\", 3}}");
    CSV_IS("\" 1 \", 2\n", "", "{{1, 2}}");
    CSV_IS("007,-0,0x1F,.5,5.,1E+05", "", "{{7, 0, 31, 0.5, 5.0, 100000.0}}");
    CSV_IS("1d3,1*^3,1/2,$5,5%,e5,5.e,--5,1_0,+", "",
           "{{\"1d3\", \"1*^3\", \"1/2\", \"$5\", \"5%\", \"e5\", \"5.e\", \"--5\", \"1_0\", \"+\"}}");
    CSV_IS("9223372036854775807", "", "{{9223372036854775807}}");
    CSV_IS("9223372036854775808", "", "{{9.223372036854776*^18}}");
    CSV_IS("1e400", "", "{{" NA "}}");
    CSV_IS("True,false,FALSE,yes", "", "{{True, False, False, \"yes\"}}");
    CSV_IS("NA,-,NaN,null,None", "", "{{" NA ", " NA ", " NA ", " NA ", \"None\"}}");
    CSV_IS("2024-02-29,2024-02-30,12:30,25:00", "",
           "{{DateObject[{2024, 2, 29}, \"Day\"], \"2024-02-30\", TimeObject[{12, 30, 0}, \"Second\", None], \"25:00\"}}");
    CSV_IS("2024-01-01 10:00:05,2024-01-01T01:30:00+02:00", "",
           "{{DateObject[{2024, 1, 1, 10, 0, 5}, \"Second\", \"Gregorian\", None], "
           "DateObject[{2023, 12, 31, 23, 30, 0}, \"Second\", \"Gregorian\", 0.0]}}");

    /* the header row */
    CSV_IS("a,,a\n1,2,3", "", "{{\"a\", \"Column2\", \"a-1\"}, {1, 2, 3}}");
    CSV_IS("a-1,a,a\n1,2,3", "", "{{\"a-1\", \"a\", \"a-2\"}, {1, 2, 3}}");
    CSV_IS("a,b\nc,d", ", \"RowCount\"", "2");
    CSV_IS("a,b\n1,2", ", \"RowCount\"", "1");
    CSV_IS("1.5\n1\n2", "", "{{1.5}, {1.0}, {2.0}}");
    CSV_IS("x,2020\nfoo,1", "", "{{\"x\", 2020}, {\"foo\", 1}}");
    CSV_IS("1,2\n3,4", ", \"HeaderLines\" -> 1", "{{\"1\", \"2\"}, {3, 4}}");
    CSV_IS("a,b\n1,2", ", \"HeaderLines\" -> 0", "{{\"a\", \"b\"}, {\"1\", \"2\"}}");
    CSV_IS("a,b\n1,2\n3,4", ", \"HeaderLines\" -> {1, 1}", "{{2}, {4}}");
    CSV_IS("a,b\n1,2\n3,4", ", \"HeaderLines\" -> 2", "{{3, 4}}");
    CSV_IS("junk\na,b\n1,2", ", \"SkipLines\" -> 1", "{{\"a\", \"b\"}, {1, 2}}");

    /* no row is ever dropped for its length */
    CSV_IS("1,2,3\n4\n5,6\n", "", "{{1, 2, 3}, {4}, {5, 6}}");
    CSV_IS("1,2\n3", ", \"FillRows\" -> True", "{{1, 2}, {3, " NA "}}");
    CSV_IS("1,2,3\n4\n", ", \"Dimensions\"", "{2, 3}");

    /* options and elements */
    CSV_IS("1,2\n,NA", ", \"EmptyField\" -> 0", "{{1, 2}, {0, " NA "}}");
    CSV_IS("1,2\n,NA", ", \"MissingValues\" -> x", "{{1, 2}, {x, x}}");
    CSV_IS("a,b\n1,NA", ", \"Numeric\" -> False", "{{\"a\", \"b\"}, {\"1\", " NA "}}");
    CSV_IS("a,b\n1,2.5", ", \"ColumnTypes\"", "<|\"a\" -> \"Integer64\", \"b\" -> \"Real64\"|>");
    CSV_IS("a,b\n1,2.5", ", \"ColumnLabels\"", "{\"a\", \"b\"}");
    CSV_IS("1,2", ", \"ColumnLabels\"", "None");
    CSV_IS("a,b\n1,02", ", \"RawData\"", "{{\"a\", \"b\"}, {\"1\", \"02\"}}");
    CSV_IS("a,b\n1,2\n3,4", ", {\"Data\", -1}", "{3, 4}");
    CSV_IS("a,b\n1,2\n3,4", ", {\"Data\", All, \"b\"}", "{2, 4}");
    CSV_IS("a,b\n1,2\n3,4", ", {\"Data\", All, {\"b\"}}", "{{\"b\"}, {2}, {4}}");
    CSV_IS("a,b\n1,2\n3,4", ", {\"CSV\", \"Data\", {2}, 1}", "{3}");
    CSV_IS("1,2\n3\n", ", {\"Data\", All, 2}", "{2, " NA "}");
    SCIIO_FAILS("Import[\"$Dt.csv\", {\"Data\", 9}]");
    SCIIO_FAILS("Import[\"$Dt.csv\", {\"Data\", All, \"zz\"}]");
    SCIIO_FAILS("Import[\"$Dt.csv\", {\"Data\", 1, 1, 1}]");
    SCIIO_FAILS("Import[\"$Dt.csv\", \"NoSuchElement\"]");
    SCIIO_FAILS("Import[\"$Dt.csv\", \"HeaderLines\" -> -1]");
    SCIIO_FAILS("Import[\"$Dt.csv\", CharacterEncoding -> \"Klingon\"]");
    SCIIO_FAILS("Import[\"$Dnope.csv\"]");
    write_file("nul.csv", "a\0b,1\n", 6);
    SCIIO_FAILS("Import[\"$Dnul.csv\"]");

    /* encodings */
    CSV_IS("\xEF\xBB\xBFx,y\n1,2", "", "{{\"x\", \"y\"}, {1, 2}}");
    CSV_IS("caf\xC3\xA9", "", "{{\"caf\xC3\xA9\"}}");
    CSV_IS("caf\xE9", "", "{{\"caf\xC3\xA9\"}}");
    CSV_IS("\x80", ", CharacterEncoding -> \"WindowsANSI\"", "{{\"\xE2\x82\xAC\"}}");
    write_file("u16.csv", "\xFF\xFE" "a\0,\0\xE9\0\n\0" "1\0,\0" "2\0", 16);
    SCIIO_IS("Import[\"$Du16.csv\"]", "{{\"a\", \"\xC3\xA9\"}, {1, 2}}");

    /* the format by name, TSV, and a round trip through Export */
    write_file("t.tsv", "a\tb,c\n1\t\"2\t3\"\n", 14);
    SCIIO_IS("Import[\"$Dt.tsv\"]", "{{\"a\", \"b,c\"}, {1, \"2\\t3\"}}");
    write_file("t.dat", "1,2\n", 4);
    SCIIO_IS("Import[\"$Dt.dat\", \"csv\"]", "{{1, 2}}");
    SCIIO_IS("Import[\"$Dt.dat\", \"TSV\"]", "{{\"1,2\"}}");
    SCIIO_IS("Import[\"$Dt.tsv\", \"Lines\"]", "{\"a\\tb,c\", \"1\\t\\\"2\\t3\\\"\"}");
    SCIIO_TRUE("With[{d = {{\"n\", \"v\"}, {\"a,b\", 1}, {\"q\\\"z\", 2}}}, Import[Export[\"$Dr.csv\", d]] === d]");
    SCIIO_TRUE("With[{d = Partition[Range[60000], 3]}, Import[Export[\"$Dr.csv\", d]] === d]");
    SCIIO_TRUE("Developer`PackedArrayQ[Import[\"$Dr.csv\"]]");
    SCIIO_TRUE("Head[Import[\"$Dr.csv\", \"ArrayType\" -> \"NDArray\"]] === NDArray");
}

/* ------------------------------------------------------------------- XLSX */

typedef struct { const char* name; const char* text; } Part;

static uint32_t crc32_of(const char* s, size_t n)
{
    uint32_t c = 0xFFFFFFFFu;
    int k;
    while (n--) {
        c ^= (unsigned char)*s++;
        for (k = 0; k < 8; k++) c = (c >> 1) ^ (0xEDB88320u & (0u - (c & 1u)));
    }
    return ~c;
}

static size_t le(char* p, uint32_t v, int n)
{
    int i;
    for (i = 0; i < n; i++) p[i] = (char)(v >> (8 * i));
    return (size_t)n;
}

/* An archive of uncompressed members. */
static void write_zip(const char* file, const Part* part, int np)
{
    static char z[65536], dir[4096];
    size_t n = 0, d = 0;
    int i;
    for (i = 0; i < np; i++) {
        uint32_t len = (uint32_t)strlen(part[i].text), nl = (uint32_t)strlen(part[i].name);
        uint32_t crc = crc32_of(part[i].text, len), at = (uint32_t)n;
        n += le(z + n, 0x04034b50u, 4); n += le(z + n, 20, 2); n += le(z + n, 0, 4); n += le(z + n, 0x5C210000u, 4);
        n += le(z + n, crc, 4); n += le(z + n, len, 4); n += le(z + n, len, 4);
        n += le(z + n, nl, 2); n += le(z + n, 0, 2);
        memcpy(z + n, part[i].name, nl); n += nl;
        memcpy(z + n, part[i].text, len); n += len;
        d += le(dir + d, 0x02014b50u, 4); d += le(dir + d, 20, 2); d += le(dir + d, 20, 2); d += le(dir + d, 0, 4);
        d += le(dir + d, 0x5C210000u, 4);
        d += le(dir + d, crc, 4); d += le(dir + d, len, 4); d += le(dir + d, len, 4);
        d += le(dir + d, nl, 2); d += le(dir + d, 0, 4); d += le(dir + d, 0, 4); d += le(dir + d, 0, 4);
        d += le(dir + d, at, 4);
        memcpy(dir + d, part[i].name, nl); d += nl;
    }
    i = (int)n;
    memcpy(z + n, dir, d); n += d;
    n += le(z + n, 0x06054b50u, 4); n += le(z + n, 0, 4); n += le(z + n, (uint32_t)np, 2); n += le(z + n, (uint32_t)np, 2);
    n += le(z + n, (uint32_t)d, 4); n += le(z + n, (uint32_t)i, 4); n += le(z + n, 0, 2);
    write_file(file, z, n);
}

#define OD "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
#define REL(id, type, target) "<Relationship Id=\"" id "\" Type=\"" OD "/" type "\" Target=\"" target "\"/>"

/* A workbook of two sheets, "Main" with the given rows and "R & D" with one
 * cell in C3, the date system and the strings and formats the checks use. */
static void write_book(const char* file, const char* props, const char* rows)
{
    static char sheet[16384], book[2048];
    Part p[7];
    snprintf(book, sizeof book, "<?xml version=\"1.0\"?><workbook xmlns:r=\"" OD "\">%s<sheets>"
             "<sheet name=\"Main\" sheetId=\"1\" r:id=\"rId1\"/>"
             "<sheet name=\"R &amp; D\" sheetId=\"2\" r:id=\"rId2\"/></sheets></workbook>", props);
    snprintf(sheet, sizeof sheet, "<?xml version=\"1.0\"?><!-- c --><x:worksheet xmlns:x=\"m\"><x:sheetData>%s"
             "</x:sheetData></x:worksheet>", rows);
    p[0].name = "_rels/.rels";
    p[0].text = "<Relationships>" REL("a", "officeDocument", "/xl/workbook.xml") "</Relationships>";
    p[1].name = "xl/workbook.xml";
    p[1].text = book;
    p[2].name = "xl/_rels/workbook.xml.rels";
    p[2].text = "<Relationships>" REL("rId1", "worksheet", "worksheets/sheet1.xml")
                REL("rId2", "worksheet", "../xl/worksheets/sheet2.xml") REL("rId3", "sharedStrings", "sharedStrings.xml")
                REL("rId4", "styles", "styles.xml") "</Relationships>";
    p[3].name = "xl/worksheets/sheet1.xml";
    p[3].text = sheet;
    p[4].name = "xl/worksheets/sheet2.xml";
    p[4].text = "<worksheet><sheetData><row r=\"3\"><c r=\"C3\"><v>7</v></c></row></sheetData></worksheet>";
    p[5].name = "xl/sharedStrings.xml";
    p[5].text = "<sst><si><t>a &amp; b &#233;&#xe9;</t></si><si><r><t>rich </t></r><r><rPr><b/></rPr><t>text</t></r></si>"
                "<si><t>base</t><rPh sb=\"0\" eb=\"1\"><t>no</t></rPh></si><si><t>x_x000D_\r\ny</t></si><si/></sst>";
    p[6].name = "xl/styles.xml";
    p[6].text = "<styleSheet><numFmts><numFmt numFmtId=\"164\" formatCode=\"yyyy\\-mm\\-dd\"/>"
                "<numFmt numFmtId=\"165\" formatCode=\"[Red]0.00&quot;days&quot;\"/>"
                "<numFmt numFmtId=\"166\" formatCode=\"[h]:mm\"/></numFmts>"
                "<cellStyleXfs><xf numFmtId=\"14\"/></cellStyleXfs>"
                "<cellXfs><xf numFmtId=\"0\"/><xf numFmtId=\"14\"/><xf numFmtId=\"164\"/><xf numFmtId=\"165\"/>"
                "<xf numFmtId=\"166\"/><xf numFmtId=\"4\"/></cellXfs></styleSheet>";
    write_zip(file, p, 7);
}

static void xlsx_is(const char* rows, const char* spec, const char* want, int line)
{
    char in[512];
    write_book("b.xlsx", "", rows);
    snprintf(in, sizeof in, "Import[\"$Db.xlsx\", %s]", spec);
    sciio_check_is(in, want, __FILE__, line);
}
#define XLSX_IS(rows, spec, want) xlsx_is(rows, spec, want, __LINE__)
#define ROW(n, cells) "<x:row r=\"" #n "\">" cells "</x:row>"
#define C(ref, attrs, v) "<x:c r=\"" ref "\" " attrs "><x:v>" v "</x:v></x:c>"
#define F(ref, f) "<x:c r=\"" ref "\">" f "<x:v>1</x:v></x:c>"

static void xlsx_tests(void)
{
    /* a compressed archive; a table of numbers is packed */
    write_file("z.xlsx", (const char*)k_deflated, sizeof k_deflated);
    SCIIO_TRUE("Import[\"$Dz.xlsx\"] === {N[Table[i j, {i, 4}, {j, 4}]]}");
    SCIIO_TRUE("Developer`PackedArrayQ[Import[\"$Dz.xlsx\", {\"Data\", 1}]]");
    SCIIO_TRUE("Head[Import[\"$Dz.xlsx\", {\"Data\", 1}, \"ArrayType\" -> \"NDArray\"]] === NDArray");

    /* sheets */
    write_book("b.xlsx", "", ROW(1, C("A1", "", "1") C("B1", "", "2")));
    SCIIO_IS("Import[\"$Db.xlsx\"]", "{{{1.0, 2.0}}, {{\"\", \"\", \"\"}, {\"\", \"\", \"\"}, {\"\", \"\", 7.0}}}");
    SCIIO_IS("Import[\"$Db.xlsx\", \"Sheets\"]", "{\"Main\", \"R & D\"}");
    SCIIO_IS("Import[\"$Db.xlsx\", \"SheetCount\"]", "2");
    SCIIO_IS("Import[\"$Db.xlsx\", \"Dimensions\"]", "<|\"Main\" -> {1, 2}, \"R & D\" -> {3, 3}|>");
    SCIIO_IS("Import[\"$Db.xlsx\", {\"Data\", \"R & D\", 3, 3}]", "7.0");
    SCIIO_IS("Import[\"$Db.xlsx\", {\"Sheets\", -1, 3}]", "{\"\", \"\", 7.0}");
    SCIIO_IS("Import[\"$Db.xlsx\", {\"XLSX\", \"Data\", {\"Main\"}, All, 2}]", "{{2.0}}");
    SCIIO_IS("Import[\"$Db.xlsx\", {\"Data\", 2}, \"EmptyField\" -> 0]", "{{0, 0, 0}, {0, 0, 0}, {0, 0, 7.0}}");
    SCIIO_IS("Import[\"$Db.xlsx\", {\"Data\", 2}, \"HeaderLines\" -> {2, 1}]", "{{\"\", 7.0}}");
    SCIIO_FAILS("Import[\"$Db.xlsx\", {\"Data\", \"Nope\"}]");
    SCIIO_FAILS("Import[\"$Db.xlsx\", {\"Data\", 3}]");
    SCIIO_FAILS("Import[\"$Db.xlsx\", {\"Data\", 1, 9}]");
    SCIIO_FAILS("Import[\"$Db.xlsx\", \"NoSuchElement\"]");
    XLSX_IS("", "{\"Data\", 1}", "{{}}");

    /* cell types */
    XLSX_IS(ROW(1, C("A1", "t=\"s\"", "0") C("B1", "t=\"s\"", "1") C("C1", "t=\"s\"", "2") C("D1", "t=\"s\"", "4")),
            "{\"Data\", 1, 1}", "{\"a & b \xC3\xA9\xC3\xA9\", \"rich text\", \"base\", \"\"}");
    XLSX_IS(ROW(1, C("A1", "t=\"s\"", "3")), "{\"Data\", 1}", "{{\"x\\r\\ny\"}}");
    XLSX_IS(ROW(1, C("A1", "t=\"b\"", "1") C("B1", "t=\"b\"", "0") C("C1", "t=\"e\"", "#N/A")
                   C("D1", "t=\"str\"", "<![CDATA[<x>]]>") "<x:c r=\"E1\" t=\"inlineStr\"><x:is><x:t>in</x:t></x:is></x:c>"),
            "{\"Data\", 1}", "{{True, False, " NA ", \"<x>\", \"in\"}}");
    /* gaps, a styled empty cell, cells without references */
    XLSX_IS(ROW(2, C("B2", "", "1.5E-3") "<x:c r=\"C2\" s=\"1\"/>"), "{\"Data\", 1}",
            "{{\"\", \"\", \"\"}, {\"\", 0.0015, \"\"}}");
    XLSX_IS("<x:row><x:c><x:v>1</x:v></x:c><x:c><x:v>2</x:v></x:c></x:row><x:row><x:c><x:v>3</x:v></x:c></x:row>",
            "{\"Data\", 1}", "{{1.0, 2.0}, {3.0, \"\"}}");

    /* dates: by format, on both sides of the 1900 leap day, and times */
    XLSX_IS(ROW(1, C("A1", "s=\"1\"", "45292.75") C("B1", "s=\"3\"", "45292") C("C1", "s=\"5\"", "45292")),
            "{\"Data\", 1, 1}", "{DateObject[{2024, 1, 1, 18, 0, 0.0}, \"Instant\", \"Gregorian\", None], 45292.0, 45292.0}");
    XLSX_IS(ROW(1, C("A1", "s=\"2\"", "1") C("B1", "s=\"2\"", "60") C("C1", "s=\"4\"", "0.5")), "{\"Data\", 1, 1}",
            "{DateObject[{1900, 1, 1, 0, 0, 0.0}, \"Instant\", \"Gregorian\", None], "
            "DateObject[{1900, 3, 1, 0, 0, 0.0}, \"Instant\", \"Gregorian\", None], "
            "TimeObject[{12, 0, 0.0}, \"Instant\", None]}");
    write_book("d.xlsx", "<workbookPr date1904=\"1\"/>", ROW(1, C("A1", "s=\"1\"", "1000")));
    SCIIO_IS("Import[\"$Dd.xlsx\", {\"Data\", 1, 1, 1}]",
             "DateObject[{1906, 9, 27, 0, 0, 0.0}, \"Instant\", \"Gregorian\", None]");

    /* formulas, one shared over a range */
    XLSX_IS(ROW(1, F("A1", "<x:f>1+1</x:f>") F("B1", "<x:f t=\"shared\" ref=\"B1:C2\" si=\"0\">A1+$A1+A$1+LOG10(Z9)&amp;\"A1\"</x:f>"))
            ROW(2, C("A2", "", "5") F("C2", "<x:f t=\"shared\" si=\"0\"/>")), "{\"Formulas\", 1}",
            "{{\"1+1\", \"A1+$A1+A$1+LOG10(Z9)&\\\"A1\\\"\", \"\"}, "
            "{\"\", \"\", \"B2+$A2+B$1+LOG10(AA10)&\\\"A1\\\"\"}}");

    /* broken files are refused */
    write_file("g.xlsx", "not a zip archive", 17);
    SCIIO_FAILS("Import[\"$Dg.xlsx\"]");
    write_file("ole.xlsx", "\xD0\xCF\x11\xE0\xA1\xB1\x1A\xE1........", 16);
    SCIIO_FAILS("Import[\"$Dole.xlsx\"]");
    truncate_copy("z.xlsx", "tr.xlsx", 700);
    SCIIO_FAILS("Import[\"$Dtr.xlsx\"]");
    SCIIO_FAILS("Import[\"$Dnope.xlsx\"]");
    write_book("e.xlsx", "", ROW(1, C("A1", "t=\"s\"", "99")));
    SCIIO_FAILS("Import[\"$De.xlsx\"]");
    write_book("e.xlsx", "", "<x:row r=\"1\"><x:c r=\"A1\">");
    SCIIO_FAILS("Import[\"$De.xlsx\"]");
    write_book("e.xlsx", "", ROW(1, C("XFE1", "", "1")));
    SCIIO_FAILS("Import[\"$De.xlsx\"]");
}

static void sciio_table_tests(void)
{
    csv_tests();
    xlsx_tests();
}
#undef NA
#undef OD
#undef REL
#undef ROW
#undef C
#undef F
