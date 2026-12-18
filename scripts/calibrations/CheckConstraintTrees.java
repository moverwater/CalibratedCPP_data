// Read each constraint tree with CalibratedCPP's CalibrationForestParser, the parser behind BEAUti's
// "Import Newick..." in the Calibration Manager, and print its clades in a canonical form:
//
//   name <TAB> lower <TAB> upper <TAB> sorted,comma,separated,taxa
//
// export_constraint_trees.py --verify runs this in the container and compares the output with the
// clades it read from the XMLs.
//
//   java --module-path "$MODDIR" --add-modules ALL-MODULE-PATH CheckConstraintTrees.java FILE...

import calibration.CalibrationForestParser;
import calibration.CalibrationNode;
import calibrationprior.CalibrationCladePrior;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.TreeSet;

public class CheckConstraintTrees {
    public static void main(String[] args) throws Exception {
        for (String file : args) {
            CalibrationForestParser forest = new CalibrationForestParser();
            forest.initByName("newick", Files.readString(Path.of(file)));
            System.out.println("# " + Path.of(file).getFileName() + "\t" + forest.getAllTaxa().size() + " taxa");
            List<String> lines = new ArrayList<>();
            for (CalibrationNode node : forest.getAllNodes()) {
                CalibrationCladePrior prior = node.getCalibrationCladePrior();
                TreeSet<String> taxa = new TreeSet<>(node.taxa.asStringList());
                lines.add(String.join("\t",
                        String.valueOf(node.taxa.getID()),
                        prior == null ? "NA" : String.valueOf(prior.getLower()),
                        prior == null ? "NA" : String.valueOf(prior.getUpper()),
                        String.join(",", taxa)));
            }
            lines.stream().sorted().forEach(System.out::println);
        }
    }
}
