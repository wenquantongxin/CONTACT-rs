// Export every scalar result channel of a Simpack .sbr file to a tab-separated text file.
// Usage: simpack-post -s export_sbr.qs <out.tsv> <result.sbr>
// Line format: <tree path> TAB <description> TAB <number of values> TAB <values separated by blanks>
function walk(item, path, f, depth) {
    var n = item.getNumChildren();
    for (var i = 0; i < n; ++i) {
        var c = item.getChild(i);
        var p = path + "/" + c.id;
        var nv = c.numValues;
        if (c.channelType !== undefined && nv > 1) {
            f.writeLine(p + "\t" + c.description + "\t" + nv + "\t" + c.values.join(" "));
        }
        if (depth < 16) {
            walk(c, p, f, depth + 1);
        }
    }
}

function main(args) {
    var out = args[0];
    var sbr = args[1];
    var proj = Spck.addProject();
    var res = proj.addResultFile(sbr);
    var f = new File(out);
    var mode = (File.WriteOnly !== undefined) ? File.WriteOnly : File.WRITE_ONLY;
    f.open(mode);
    f.writeLine("# sbr: " + sbr + " model: " + res.modelName);
    walk(res, res.id, f, 0);
    f.close();
}
