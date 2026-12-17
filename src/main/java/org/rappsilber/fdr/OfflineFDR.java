/*
 * Copyright 2015 Lutz Fischer <lfischer at staffmail.ed.ac.uk>.
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *      http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */
package org.rappsilber.fdr;

import java.io.File;
import java.io.FileNotFoundException;
import java.io.PrintWriter;
import java.io.StringWriter;
import java.io.UnsupportedEncodingException;
import java.nio.charset.Charset;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.text.NumberFormat;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.IdentityHashMap;
import java.util.Iterator;
import java.util.Locale;
import java.util.RandomAccess;
import java.util.logging.Level;
import java.util.logging.Logger;
import org.rappsilber.data.csv.CSVRandomAccess;
import org.rappsilber.fdr.calculation.CheckValid;
import org.rappsilber.fdr.calculation.FDR;
import org.rappsilber.fdr.calculation.FDRImplement;
import org.rappsilber.fdr.calculation.ValidityCheckImplement;
import org.rappsilber.fdr.entities.DirectionalPeptidePair;
import org.rappsilber.fdr.entities.PSM;
import org.rappsilber.fdr.entities.Peptide;
import org.rappsilber.fdr.entities.PeptidePair;
import org.rappsilber.fdr.entities.Protein;
import org.rappsilber.fdr.entities.ProteinGroupDirectionalLink;
import org.rappsilber.fdr.entities.ProteinGroupDirectionalPair;
import org.rappsilber.fdr.entities.ProteinGroupLink;
import org.rappsilber.fdr.entities.ProteinGroupPair;
import org.rappsilber.fdr.entities.Site;
import org.rappsilber.fdr.entities.ProteinGroup;
import org.rappsilber.fdr.filter.PSMFilter;
import org.rappsilber.fdr.filter.SingleSubScoreFilter;
import org.rappsilber.fdr.result.FDRResult;
import org.rappsilber.fdr.result.FDRResultLevel;
import org.rappsilber.fdr.result.SubGroupFdrInfo;
import org.rappsilber.fdr.entities.AbstractFDRElement;
import org.rappsilber.fdr.entities.FDRSelfAdd;
import org.rappsilber.fdr.filter.DeltaScorePercentFilter;
import org.rappsilber.fdr.utils.CalculateWriteUpdate;
import org.rappsilber.fdr.utils.DualMaximisingStatus;
import org.rappsilber.fdr.utils.HashedArrayList;
import org.rappsilber.fdr.utils.MZIdentMLOwner;
import org.rappsilber.fdr.utils.MaximisingStatus;
import org.rappsilber.fdr.utils.MaximizeLevelInfo;
import org.rappsilber.fdr.utils.MaximizeLevelInfoInteger;
import org.rappsilber.fdr.utils.MaximizingUpdate;
import org.rappsilber.fdr.utils.MiscUtils;
import org.rappsilber.utils.AutoIncrementValueMap;
import org.rappsilber.utils.CountOccurence;
import org.rappsilber.utils.DoubleArrayList;
import org.rappsilber.utils.RArrayUtils;
import org.rappsilber.utils.NullOutputStream;
import org.rappsilber.utils.SelfAddHashSet;
import org.rappsilber.utils.UpdateableInteger;
import org.rappsilber.utils.Version;
import org.rappsilber.utils.statistic.StreamingStatsEstimator;
import rappsilber.ms.sequence.AminoAcid;
import rappsilber.utils.MyArrayUtils;

/**
 *
 * @author lfischer
 */
public abstract class OfflineFDR {

    public static enum Normalisation {
        None, FDR_Based, Auto_Score, Decoy_Scores, All_Scores
    }
    /**
     * store all psm
     */
    protected SelfAddHashSet<PSM> allPSMs = new SelfAddHashSet<PSM>();

    /** Protein groups that survived round 1 of a sequential self/between boost (non-null only during
     *  round 2's pipeline runs). Used by calculateProteinGroupFDR to clear self-support flags from
     *  groups not validated by round 1. */
    private HashSet<ProteinGroup> selfSupportedProteinGroups = null;

    /**
     * psms that passed some form of prefilter
     */
    private ArrayList<PSM> prefilteredPSMs = null;

    /**
     * store all peptide pairs
     */
    SelfAddHashSet<Peptide> allPeptides = new SelfAddHashSet<Peptide>();
    /**
     * store all Proteins
     */
    protected SelfAddHashSet<Protein> allProteins = new SelfAddHashSet<Protein>();
    /**
     * turn peptide-sequences into unique integer ids
     */
    AutoIncrementValueMap<String> m_pepIDs = new AutoIncrementValueMap<String>();
    /**
     * turn protein-accession into unique integer ids
     */
    AutoIncrementValueMap<String> m_protIDs = new AutoIncrementValueMap<String>();

    /**
     * size of the decoy independent protein pairs in terms of psms
     */
    HashMap<Integer, UpdateableInteger> protpairToSize = new HashMap<>();
    /**
     * id of a protein pair independent of target or decoy
     */
    HashMap<String, Integer> protpairToID = new HashMap<>();

//    private boolean psm_directional = false;
//    private boolean peptides_directional = false;
//    private boolean links_directional = false;
//    private boolean ppi_directional = false;
    protected int m_maximum_summed_peplength = Integer.MAX_VALUE;

    private CheckValid check = new ValidityCheckImplement(0, 2);
    private FDR calc = new FDRImplement(check);

    /**
     * is a higher score better than a lower score?
     */
    protected boolean PSMScoreHighBetter = true;
    /**
     * the version of xiFDR to be reported
     */
    private static Version xiFDRVersion;
    private int minPepPerProteinGroup = 1;
    private int minPepPerProteinGroupLink = 1;
    private int minPepPerProteinGroupPair = 1;

    private double targetPepDBSize = 999999999;
    private double decoyPepDBSize = 999999999;
    private double targetProtDBSize = 999999999;
    private double decoyProtDBSize = 999999999;
    private double targetLinkDBSize = 999999999;
    private double decoyLinkDBSize = 999999999;

    private double[] psmFDRSetting;
    private double[] peptidePairFDRSetting;
    private double[] ProteinGroupFDRSetting;
    private double[] linkFDRSetting;
    private double[] ppiFDRSetting;
    private double safetyFactorSetting;
    private boolean ignoreGroupsSetting;
    private boolean csvSummaryOnly = false;
    private boolean singleSummary = false;
    private PrintWriter singleSummaryOut;
    private String csvOutDirSetting;
    private String csvOutBaseSetting;
    public static final Integer MINIMUM_POSSIBLE_DECOY = 1;
    public static final Integer MINIMUM_POSSIBLE_RESULT = 1;
    private Integer m_linearPSMCount = null;
    private Integer m_XLPSMCount = null;
    private Integer m_linearPepCount = null;
    private Integer m_XLPepCount = null;

    public int m_minPepLength = 0;

    public int commandlineFDRDigits = 2;
    
    public boolean singleClassFDR = true;
    
    /** owner of a (optionally) created MZIdenML files */
    MZIdentMLOwner mzid_owner  = new MZIdentMLOwner("", "", "", "", "");

    /**
     * do we have PSMs with crosslinker-stubs. Basically do we have a ms2
     * cleavable crosslinker search.
     */
    private boolean stubsFound = false;
    /**
     * We normalize psm-scores by median and MAD - but to go around some quirks
     * of our score propagation scores then get shifted so that the lowest score
     * is around one.
     */
    private double psmNormOffset = 0;

    /**
     * indicates, whether the psms went through a score normalisation
     */
    private Normalisation isNormalized = Normalisation.None;

    /**
     * how many decoys does a fdr group need to have to be reported as result
     */
    private Integer minTDChance = 0;

    /**
     * I filter the cross-linker names through this hashmap, ensuring I have
     * only one string instance per cross-linker. That way comparison of
     * cross-linker can be reduced to A = B instead of A.equals(B)
     */
    HashMap<String, String> foundCrossLinker = new HashMap<>();
    /**
     * I filter the run names through this hashmap, ensuring I have only one
     * string instance per run. That way comparison of runs can be reduced to A
     * = B instead of A.equals(B)
     */
    HashMap<String, String> foundRuns = new HashMap<>();
    //HashMap<String, Integer> runToInt = new HashMap<>();
    //ArrayList<String> runs = new ArrayList<>();
    protected Locale outputlocale = Locale.getDefault();
    protected NumberFormat numberFormat = NumberFormat.getNumberInstance(outputlocale);
    private boolean stopMaximizing = false;

    private ArrayList<String> extraColumns = new ArrayList<>();
    /**
     * group between links by both proteins being observed with self-links
     */
    private boolean groupLinksByHasInternal = false;
    /**
     * group between PPIs by both proteins being observed with self-links
     */
    private boolean groupPPIByHasInternal = false;
    /**
     * group between PeptidePairs by both proteins beeing observed with
     * self-links
     */
    private boolean groupPepPairByHasInternal = false;
    /**
     * group psms-by runs
     */
    private boolean groupPSMsByRun = false;
    
    private Charset csvcharset = Charset.forName("UTF-8");

    private FDRSettings settings;

    /**
     * @return the uniquePSMs
     */
    public boolean filterUniquePSMs() {
        return settings.filterToUniquePSM();
    }

    /**
     * @param uniquePSMs the uniquePSMs to set
     */
    public void setFilterUniquePSMs(boolean uniquePSMs) {
        this.settings.setFilterToUniquePSM(uniquePSMs);
    }

//    protected HashMap<FDRLevel,HashMap<Integer,SubGroupFdrInfo>> GroupedFDRs = new HashMap<FDRLevel, HashMap<Integer, SubGroupFdrInfo>>();
    /**
     * An enum providing constants for the FDR-Levels
     */
    public static enum FDRLevel {
        PSM("PSMs"), PEPTIDE_PAIR("Peptidepairs"), PROTEINGROUP("Proteins"), PROTEINGROUPLINK("Residue Pairs"), PROTEINGROUPPAIR("Proteinpairs");
        String m_shortname;

        private FDRLevel() {
        }

        private FDRLevel(String shortName) {
            m_shortname = shortName;
        }

        @Override
        public String toString() {
            return m_shortname == null ? super.toString() : m_shortname;
        }

    }

    public OfflineFDR() {
        setOutputLocale(outputlocale);
    }

    public OfflineFDR(int[] peptideLengthGroups) {
        this();
        PeptidePair.setLenghtGroup(peptideLengthGroups);
    }

    public void normalizePSMs(Normalisation how) {
        switch (how) {
            case FDR_Based:
                normalizePSMsToFDR();
                break;
            case Auto_Score:
                normalizePSMs();
                break;
            case All_Scores:
                normalisePSMsAll();
                break;
            case Decoy_Scores:
                normalisePSMsByDecoy();
                break;
        }
    }

    public boolean canDecoyNormlise() {
        int decoy = 0;
        int count = allPSMs.size();
        for (PSM p : allPSMs) {
            if (p.isDecoy()) {
                decoy++;
            }
            if (decoy > count / 5 && decoy > 1000) {
                return true;
            }
        }
        return false;

    }

    public void normalizePSMs() {
        if (canDecoyNormlise()) {
            normalisePSMsByDecoy();
            this.setNormalised(Normalisation.Decoy_Scores);
            return;
        }
        this.setNormalised(Normalisation.All_Scores);
        normalisePSMsAll();
    }

    public void coNormalizePSMs(OfflineFDR newData, Normalisation how) {
        if (how == Normalisation.Auto_Score) {
            if (canDecoyNormlise() && newData.canDecoyNormlise()) {
                how = Normalisation.Decoy_Scores;
            } else {
                how = Normalisation.All_Scores;
            }
        }
        if (this.isNormalized() != how) {
            this.normalizePSMs(how);
        }

        if (newData.isNormalized() != how) {
            newData.normalizePSMs(how);
        }

        // if we shift by score we need to adapt the offset
        if (how == Normalisation.Decoy_Scores || how == Normalisation.All_Scores) {
            double shift = 0;
            OfflineFDR toShift = this;
            if (newData.psmNormOffset < psmNormOffset) {
                toShift = newData;
                shift = psmNormOffset - newData.psmNormOffset;
                newData.psmNormOffset = psmNormOffset;
            } else {
                shift = newData.psmNormOffset - psmNormOffset;
                psmNormOffset = newData.psmNormOffset;
            }
            for (PSM psm : toShift.getAllPSMs()) {
                psm.setScore(psm.getScore() + shift);
            }
        }

    }

    public String getDistributions(String what) {
        StreamingStatsEstimator sse = new StreamingStatsEstimator(0.001);
        what = what.toLowerCase();
        if (what.contentEquals("decoy")) {
            for (PSM p : allPSMs) {
                if (p.isDecoy()) {
                    sse.addValue(p.getScore());
                }
            }
        } else if (what.contentEquals("tt")) {
            for (PSM p : allPSMs) {
                if (!p.isDecoy()) {
                    sse.addValue(p.getScore());
                }
            }
        } else if (what.contentEquals("td")) {
            for (PSM p : allPSMs) {
                if (p.isTD()) {
                    sse.addValue(p.getScore());
                }
            }

        } else if (what.contentEquals("dd")) {
            for (PSM p : allPSMs) {
                if (p.isDD()) {
                    sse.addValue(p.getScore());
                }
            }
        } else {
            for (PSM p : allPSMs) {
                sse.addValue(p.getScore());
            }
        }
        return sse.dumpCSV();
    }

    /**
     * normalizes scores by FDR. For that we do a linear interpolation between
     * the FDRs of TD-matches.
     */
    public void normalizePSMsToFDR() {
        // get all psms
        ArrayList<PSM> scorePSMs = new ArrayList<>(allPSMs);
        scorePSMs.sort(new Comparator<PSM>() {
            @Override
            public int compare(PSM o1, PSM o2) {
                return Double.compare(o2.getScore(), o1.getScore());
            }
        });
        int size = scorePSMs.size();
        ArrayList<Double> fdrs = new ArrayList<>();
        ArrayList<Integer> positions = new ArrayList<>();
        // only accept unique PSMs
        HashSet<String> keys = new HashSet<>(scorePSMs.size() / 2);

        double FDR = 0;
        fdrs.add(0d);
        positions.add(0);
        PSM psm = scorePSMs.get(0);

        double tt = (psm.isTT() ? 1 : 0);
        double td = (psm.isTD() ? 1 : 0);
        double dd = (psm.isDD() ? 1 : 0);

        int lastPos = 0;
        for (int p = 1; p < size; p++) {
            psm = scorePSMs.get(p);
            // only considere the first encounter of a peptide-pair linksite and charge state combination
            if (!keys.contains(psm.getNonDirectionalUnifyingKey())) {
                keys.add(psm.getNonDirectionalUnifyingKey());
                
                if (psm.isTT()) {
                    tt++;
                }
                
                if (psm.isTD()) {
                    td++;
                    
                    // we found a td
                    if (td < dd) {
                        FDR = 0;
                    } else {
                        FDR = (td - dd) / tt;
                    }
                    
                    // is it lower then a previous FDRs
                    while (FDR < fdrs.get(fdrs.size() - 1)) {
                        positions.remove(fdrs.size() - 1);
                        fdrs.remove(fdrs.size() - 1);
                    }
                    psm.setFDR(FDR);
                    positions.add(p);
                    fdrs.add(FDR);
                    lastPos = p;
                }
                if (psm.isDD()) {
                    dd++;
                }
            }
        }
        
        if (lastPos < scorePSMs.size() - 1) {
            if (td < dd) {
                FDR = 0;
            } else {
                FDR = (td - dd) / tt;
            }
            while (FDR < fdrs.get(fdrs.size() - 1)) {
                positions.remove(fdrs.size() - 1);
                fdrs.remove(fdrs.size() - 1);
            }
            positions.add(scorePSMs.size() - 1);
            fdrs.add(FDR);
        }

        int lowerFDRentry = 0;
        int higherFDRentry = 1;
        int lowerFDRpos = positions.get(0);
        int higherFDRpos = positions.get(1);

        PSM l = scorePSMs.get(0);
        l.setFDR(0);
        PSM h = scorePSMs.get(higherFDRpos);

        for (int p = 0; p < scorePSMs.size(); p++) {

            if (p == higherFDRpos) {
                lowerFDRpos = higherFDRpos;
                if (p < scorePSMs.size() - 1) {
                    higherFDRentry++;
                    higherFDRpos = positions.get(higherFDRentry);
                    l = h;
                    h = scorePSMs.get(higherFDRpos);
                }
            }

            PSM e = scorePSMs.get(p);

            e.setLowerFDRTD(l);
            e.setHigherFDRTD(h);
        }
        double[] newScores = new double[scorePSMs.size()];
        for (int p = 0; p < size; p++) {
            PSM e = scorePSMs.get(p);
            // turn the FDR into a score
            newScores[p] = 10 * (1 - e.getEstimatedFDR());
        }
        for (int p = 0; p < size; p++) {
            scorePSMs.get(p).setScore(newScores[p]);
        }

        setNormalised(Normalisation.FDR_Based);
    }

    public void normalisePSMsByDecoy() {
        if (allPSMs.size() == 0) {
            Logger.getLogger(this.getClass().getName()).log(Level.SEVERE, "Supposedly no PSMs here");
        }
        double minScore = Double.MAX_VALUE;

        StreamingStatsEstimator sse = new StreamingStatsEstimator(0.001);
        for (PSM p : allPSMs) {
            if (p.isDecoy()) {
                sse.addValue(p.getScore());
            }
            if (minScore > p.getScore()) {
                minScore = p.getScore();
            }
        }

        double mode = sse.getModeEstimation();

        // calculate MAD but as deviade from mode
        double mad = sse.getMADEstimation(mode);

        // xifdr is not particular keen on negative scores - so we define an offset
        double offset = -(minScore - mode) / mad;
        psmNormOffset = offset;
        for (PSM p : allPSMs) {
            p.setScore((p.getScore() - mode) / mad + offset);
        }

        setNormalised(Normalisation.Decoy_Scores);
    }

    public void normalisePSMsAll() {
        if (allPSMs.size() == 0) {
            Logger.getLogger(this.getClass().getName()).log(Level.SEVERE, "Supposedly no PSMs here");
        }

        StreamingStatsEstimator sse = new StreamingStatsEstimator(0.001);
        for (PSM p : allPSMs) {
            sse.addValue(p.getScore());
        }

        double mode = sse.getModeEstimation();

        // calculate MAD but as deviade from mode
        double mad = sse.getMADEstimation(mode);

        // xifdr is not particular keen on negative scores - so we define an offset
        double offset = -(sse.getMin() - mode) / mad;
        psmNormOffset = offset;
        for (PSM p : allPSMs) {
            p.setScore((p.getScore() - mode) / mad + offset);
        }

        setNormalised(Normalisation.All_Scores);
    }

    /**
     * add a list of independently normalised psms to the current list of psms
     *
     * @param psms list of psms
     * @param offset the offset applied to this list
     */
    public void addNormalisedPsmList(SelfAddHashSet<PSM> psms, double offset) {
        double offsetdiff = psmNormOffset - offset;
        //make sure we shift the normalised median to the same place for both lists
        if (offsetdiff < 0) {
            for (PSM p : allPSMs) {
                p.setScore(p.getScore() - offsetdiff);
            }
            this.psmNormOffset -= offsetdiff;
            for (PSM p : psms) {
                p.setRun(registerRun(p.getRun()));
                if (p.getCrosslinker() != null) {
                    registerCrossLinker(p.getCrosslinker(), p);
                }
                allPSMs.add(p);
            }
        } else if (offsetdiff > 0) {
            for (PSM p : psms) {
                p.setScore(p.getScore() + offsetdiff);
                p.setRun(registerRun(p.getRun()));
                if (p.getCrosslinker() != null) {
                    registerCrossLinker(p.getCrosslinker(), p);
                }
                allPSMs.add(p);
            }
        }

//        allPSMs.addAll(psms);
    }

    /**
     * add a list of independently normalised psms to the current list of psms
     *
     * @param psms list of psms
     * @param offset the offset applied to this list
     */
    public void normaliseAndAddPsmList(OfflineFDR other, Normalisation how) {
        coNormalizePSMs(other, how);
        moveIntoRegistries(other);
        allPSMs.addAll(other.allPSMs);
        reTestInternal();
    }

    /**
     * Makes the PSMs of other use the peptides, proteins, runs and
     * cross-linkers of this instance, so that they can still be compared with
     * == (e.g. in {@link PeptidePair#setScore()}) once the PSMs are added
     * here. Afterwards other must not be used any more: its peptides point
     * to the proteins of this instance.
     * @param other the instance whose PSMs will be added to this one
     */
    protected void moveIntoRegistries(OfflineFDR other) {
        if (other.allPeptides != allPeptides) {
            // proteins first: peptides refer to them
            for (Protein p : other.allProteins) {
                allProteins.register(p);
            }
            IdentityHashMap<Peptide, Peptide> registered = new IdentityHashMap<>();
            for (Peptide pep : other.allPeptides) {
                pep.reRegisterProteins(allProteins);
                registered.put(pep, allPeptides.register(pep));
            }
            for (PSM psm : other.allPSMs) {
                // NOPEPTIDE (linear matches) is in no registry and stays as it is
                psm.replacePeptides(registered.getOrDefault(psm.getPeptide1(), psm.getPeptide1()),
                        registered.getOrDefault(psm.getPeptide2(), psm.getPeptide2()));
            }
        }
        if (other.foundRuns != foundRuns || other.foundCrossLinker != foundCrossLinker) {
            // keep the run and cross-linker strings single instances
            for (PSM psm : other.allPSMs) {
                psm.setRun(registerRun(psm.getRun()));
                if (psm.getCrosslinker() != null) {
                    registerCrossLinker(psm.getCrosslinker(), psm);
                }
            }
        }
    }

    /**
     * Peptides can get proteins from later rows or merged inputs, so whether a
     * PSM is self or between is tested again for all PSMs.
     */
    protected void reTestInternal() {
        for (PSM psm : allPSMs) {
            psm.reTestInternal();
        }
    }

    /**
     * Makes this instance use the registries of another one: peptides,
     * proteins, the peptide and protein ids, runs and cross-linkers.
     * <p>Peptides, proteins, runs and cross-linkers are single instances, so
     * they can be compared with ==. If PSMs are read into a separate instance
     * and then merged with {@link #add(OfflineFDR)}, this only holds if both
     * instances registered them in the same place. Otherwise the same peptide
     * exists as two objects, ids repeat between the instances, and
     * {@code parent.allPeptides}/{@code allProteins} miss the peptides and
     * proteins of the merged data (e.g. when resetting them).</p>
     * <p>Call this before anything is read into this instance. Without it,
     * {@link #add(OfflineFDR)} moves the PSMs into the registries of this
     * instance afterwards ({@link #moveIntoRegistries(OfflineFDR)}), so this
     * only saves that step. Not for database input: the DB readers replace
     * their protein set after reading, which would end the sharing.</p>
     * @param parent the instance this one will be added to
     */
    public void shareRegistriesWith(OfflineFDR parent) {
        if (!allPSMs.isEmpty() || !allPeptides.isEmpty() || !allProteins.isEmpty()) {
            throw new IllegalStateException("Registries can only be shared before data is read");
        }
        this.allPeptides = parent.allPeptides;
        this.allProteins = parent.allProteins;
        this.m_pepIDs = parent.m_pepIDs;
        this.m_protIDs = parent.m_protIDs;
        this.foundRuns = parent.foundRuns;
        this.foundCrossLinker = parent.foundCrossLinker;
    }

    public void add(OfflineFDR other) {
        moveIntoRegistries(other);
        allPSMs.addAll(other.allPSMs);
        reTestInternal();
        if (other.getClass().equals(this.getClass())) {
            singleClassFDR &=  other.singleClassFDR;
        } else {
            this.singleClassFDR = false;
        }
    }

    protected void levelSummary(PrintWriter summaryOut, String pepheader, FDRResultLevel level, String seperator) {

        double target_fdr = level.getTargetFDR();
        summaryOut.println("\n\"" + pepheader + "\"");
        summaryOut.print("\"Group\"");
        ArrayList<String> fdrGroups = new ArrayList<String>(level.getGroupIDs());
        java.util.Collections.sort(fdrGroups);
        for (String fg : fdrGroups) {
            summaryOut.print(seperator + "\"" + fg + "\"");
        }
        summaryOut.print("\n\"Input\"");
        for (String fg : fdrGroups) {
            summaryOut.print(seperator + (((SubGroupFdrInfo) level.getGroup(fg)).inputCount));
        }
        summaryOut.print("\n\"Input TT\"");
        for (String fg : fdrGroups) {
            summaryOut.print(seperator + ((SubGroupFdrInfo) level.getGroup(fg)).TT);
        }
        summaryOut.print("\n\"Input TD\"");
        for (String fg : fdrGroups) {
            summaryOut.print(seperator + ((SubGroupFdrInfo) level.getGroup(fg)).TD);
        }
        summaryOut.print("\n\"Input DD\"");
        for (String fg : fdrGroups) {
            summaryOut.print(seperator + ((SubGroupFdrInfo) level.getGroup(fg)).DD);
        }
        summaryOut.print("\n\"passing fdr (" + target_fdr + ")\"");
        for (String fg : fdrGroups) {
            summaryOut.print(seperator + ((SubGroupFdrInfo) level.getGroup(fg)).results.size());
        }
        summaryOut.print("\n\"FDR TT\"");
        for (String fg : fdrGroups) {
            summaryOut.print(seperator + ((SubGroupFdrInfo) level.getGroup(fg)).resultTT);
        }
        summaryOut.print("\n\"FDR TD\"");
        for (String fg : fdrGroups) {
            summaryOut.print(seperator + ((SubGroupFdrInfo) level.getGroup(fg)).resultTD);
        }
        summaryOut.print("\n\"FDR DD\"");
        for (String fg : fdrGroups) {
            summaryOut.print(seperator + ((SubGroupFdrInfo) level.getGroup(fg)).resultDD);
        }
        summaryOut.print("\n\"higher fdr\"");
        for (String fg : fdrGroups) {
            summaryOut.print(seperator + ((SubGroupFdrInfo) level.getGroup(fg)).higherFDR);
        }
        summaryOut.print("\n\"lower fdr\"");
        for (String fg : fdrGroups) {
            summaryOut.print(seperator + ((SubGroupFdrInfo) level.getGroup(fg)).lowerFDR);
        }
        summaryOut.print("\nfinal");
        for (String fg : fdrGroups) {
            summaryOut.print(seperator + ((SubGroupFdrInfo) level.getGroup(fg)).filteredResult.size());
        }
        summaryOut.print("\n");
    }

    /**
     * @return the peptides_directional
     */
    public boolean isPeptides_directional() {
        return settings.isPeptidePairDirectional();
    }

    /**
     * @param peptides_directional the peptides_directional to set
     */
    public void setPeptides_directional(boolean peptides_directional) {
        settings.setPeptidePairDirectional(peptides_directional);
    }

    /**
     * @return the links_directional
     */
    public boolean isLinks_directional() {
        return settings.isLinkDirectional();
    }

    /**
     * @param links_directional the links_directional to set
     */
    public void setLinks_directional(boolean links_directional) {
        settings.setLinkDirectional(links_directional);
    }

    /**
     * @return the ppi_directional
     */
    public boolean isPpi_directional() {
        return settings.isPPIDirectional();
    }

    /**
     * @param ppi_directional the ppi_directional to set
     */
    public void setPpi_directional(boolean ppi_directional) {
        settings.setPPIDirectional(ppi_directional);
    }

    /**
     * @return the psm_directional
     */
    public boolean isPsm_directional() {
        return settings.isPSMDirectional();
    }

    /**
     * @param psm_directional the psm_directional to set
     */
    public void setPsm_directional(boolean psm_directional) {
        this.settings.setPSMDirectional(psm_directional);
    }

    public static String getLongVersionString() {
        return xiFDRVersion.toLongString();
    }

    public void setLengthGroups(int[] peptideLengthGroups) {
        PeptidePair.setLenghtGroup(peptideLengthGroups);
    }

    /**
     * adds a psm to the list folds up the scores to peptidespairs links
     * proteinpairs and proteins
     *
     * @param psmID
     * @param pepid1
     * @param pepid2
     * @param peplen1
     * @param peplen2
     * @param site1
     * @param site2
     * @param charge
     * @param score
     * @param proteinId1
     * @param proteinId2
     * @param pepPosition1
     * @param pepPosition2
     * @param scoreRation
     * @return
     */
    public PSM addMatch(String psmID, String pepSeq1, String pepSeq2, int peplen1, int peplen2, int site1, int site2, Boolean isDecoy1, Boolean isDecoy2, int charge, double score, String accession1, String description1, String accession2, String description2, int pepPosition1, int pepPosition2, double peptide1score, double peptide2score, String isSpecialCase) {
        return addMatch(psmID, pepSeq1, pepSeq2, peplen1, peplen2, site1, site2, isDecoy1, isDecoy2, charge, score, accession1, description1, accession2, description2, pepPosition1, pepPosition2, peptide1score, peptide2score, isSpecialCase, "", "", "");
    }

    public PSM addMatch(String psmID, String pepSeq1, String pepSeq2, int peplen1, int peplen2, int site1, int site2, Boolean isDecoy1, Boolean isDecoy2, int charge, double score, String accession1, String description1, String accession2, String description2, int pepPosition1, int pepPosition2, double peptide1score, double peptide2score, String isSpecialCase, String crosslinker, String run, String scan) {

        long pepid1 = m_pepIDs.toIntValue(pepSeq1);
        long pepid2 = m_pepIDs.toIntValue(pepSeq2);
        long protid1 = m_protIDs.toIntValue(accession1);
        long protid2 = m_protIDs.toIntValue(accession2);

        //return addMatch(pepSeq2, pepSeq1, accession1, accession2, protid1, description2, isDecoy1, pepid1, pepPosition1, peplen1, protid2, isDecoy2, pepid2, pepPosition2, peplen2, psmID, site1, site2, charge, score, scoreRatio, isSpecialCase);
        return addMatch(psmID, pepid1, pepid2, pepSeq1, pepSeq2, peplen1, peplen2, site1, site2, isDecoy1, isDecoy2, charge, score, protid1, accession1, description1, protid2, accession2, description2, pepPosition1, pepPosition2, "", "", peptide1score, peptide2score, isSpecialCase, crosslinker, run, scan);
    }

    /**
     * adds a psm to the list folds up the scores to peptidespairs links
     * proteinpairs and proteins
     *
     * @param psmID
     * @param pepid1
     * @param pepid2
     * @param peplen1
     * @param peplen2
     * @param site1
     * @param site2
     * @param charge
     * @param score
     * @param proteinId1
     * @param proteinId2
     * @param pepPosition1
     * @param pepPosition2
     * @param scoreRation
     * @return a peptide pair that is supported by the given match
     */
    public PSM addMatch(String psmID, Peptide peptide1, Peptide peptide2, int peplen1, int peplen2, int site1, int site2, int charge, double score, Protein proteinId1, Protein proteinId2, int pepPosition1, int pepPosition2, double peptide1Score, double peptide2Score, String isSpecialCase, String crosslinker, String run, String Scan) {
        Peptide npepid1;
        Peptide npepid2;
        int npeplen1;
        int npeplen2;
        int nsite1;
        int nsite2;
        Protein nproteinId1;
        Protein nproteinId2;
        int npepPosition1;
        int npepPosition2;
        int protcomp = proteinId1.compareDecoyUnAware(proteinId2);
        int pepcomp = peptide1.compare(peptide2);
        int sitecomp = (site1 - site2);
        //double nScoreRatio = scoreRation;
        double npeptide1Score;
        double npeptide2Score;
        
        // switching peptides for psms can mess up a lot - so disabled for now
        //if (protcomp < 0 || (protcomp == 0 && pepcomp < 0) || (protcomp == 0 && pepcomp == 0 && site1 < site2)) {
            npepid1 = peptide1;
            npepid2 = peptide2;
            npeplen1 = peplen1;
            npeplen2 = peplen2;
            nsite1 = site1;
            nsite2 = site2;
            nproteinId1 = proteinId1;
            nproteinId2 = proteinId2;
            npepPosition1 = pepPosition1;
            npepPosition2 = pepPosition2;
            npeptide1Score = peptide1Score;
            npeptide2Score = peptide2Score;

//        } else {
//            
//            npepid1 = peptide2;
//            npepid2 = peptide1;
//            npeplen1 = peplen2;
//            npeplen2 = peplen1;
//            nsite1 = site2;
//            nsite2 = site1;
//            nproteinId1 = proteinId2;
//            nproteinId2 = proteinId1;
//            npepPosition1 = pepPosition2;
//            npepPosition2 = pepPosition1;
//            npeptide1Score = peptide2Score;
//            npeptide2Score = peptide1Score;
//        }

        PSM psm = new PSM(psmID, npepid1, npepid2, (short) nsite1, (short) nsite2, nproteinId1.isDecoy(), nproteinId2.isDecoy(), (byte) charge, score, npeptide1Score, npeptide2Score);
        psm.setNegativeGrouping(isSpecialCase);

        psm.setRun(registerRun(run));
        if (crosslinker == null) {
            crosslinker = "";
        }

        registerCrossLinker(crosslinker, psm);
        psm.setScan(Scan);

        PSM regpsm = getAllPSMs().register(psm);

        return regpsm;
    }
    
    public double scorePValueScale(double score) {
        if (!PSMScoreHighBetter) {
            return 10 - (10 * score);
        }    
        return score;
    }

    protected void registerCrossLinker(String crosslinker, PSM psm) {
        String c = foundCrossLinker.get(crosslinker);
        if (c == null) {
            psm.setCrosslinker(crosslinker);
            foundCrossLinker.put(crosslinker, crosslinker);
        } else {
            psm.setCrosslinker(c);
        }
    }

    protected String registerRun(String run) {
        // ensure we have just a single instance of a string for each cross-linker and run
        // speeds up comparisons later
        String r = foundRuns.get(run);
        if (r == null) {
            r = run;
            foundRuns.put(run, run);
            //runToInt.put(run, runs.size());
        }
        return r;
    }

    /**
     * returns if a calculateWrite will only do a single calculation or a range
     * of FDR calculations
     *
     * @return
     */
    public boolean singleCalculation() {
        return getPsmFDRSetting()[0] == getPsmFDRSetting()[1]
                && getPeptidePairFDRSetting()[0] == getPeptidePairFDRSetting()[1]
                && getProteinGroupFDRSetting()[0] == getProteinGroupFDRSetting()[1]
                && getLinkFDRSetting()[0] == getLinkFDRSetting()[1]
                && getPpiFDRSetting()[0] == getPpiFDRSetting()[1];
    }

    public FDRResult calculateWriteFDR(String path, String baseName, String seperator, FDRSettings settings, CalculateWriteUpdate update) throws FileNotFoundException {
        return calculateWriteFDR(path, baseName, seperator, commandlineFDRDigits, settings, update);
    }

    public FDRResult calculateWriteFDR(String path, String baseName, String seperator, int minDigits, FDRSettings settings, final CalculateWriteUpdate update) throws FileNotFoundException {
        FDRResult result = null;
        setSettings(settings);
        Logger.getLogger(this.getClass().getName()).log(Level.INFO, "PATH: " + path);
        Logger.getLogger(this.getClass().getName()).log(Level.INFO, "BaseName: " + baseName);
        Logger.getLogger(this.getClass().getName()).log(Level.INFO, "Seperator: " + seperator);

        DoubleArrayList allvalues = new DoubleArrayList();
        allvalues.addAll(getPsmFDRSetting());
        allvalues.addAll(getPeptidePairFDRSetting());
        allvalues.addAll(getProteinGroupFDRSetting());
        allvalues.addAll(getLinkFDRSetting());
        allvalues.addAll(getPpiFDRSetting());

        String format = MiscUtils.formatStringForPrettyPrintingRelatedValues(allvalues.toDoubleArray(), minDigits);

        for (double psmfdr = Math.round(getPsmFDRSetting()[0] * 1000000); psmfdr <= Math.round(getPsmFDRSetting()[1] * 1000000); psmfdr += Math.round(getPsmFDRSetting()[2] * 1000000)) {
            for (double pepfdr = Math.round(getPeptidePairFDRSetting()[0] * 1000000); pepfdr <= Math.round(getPeptidePairFDRSetting()[1] * 1000000); pepfdr += Math.round(getPeptidePairFDRSetting()[2] * 1000000)) {
                for (double pgfdr = Math.round(getProteinGroupFDRSetting()[0] * 1000000); pgfdr <= Math.round(getProteinGroupFDRSetting()[1] * 1000000); pgfdr += Math.round(getProteinGroupFDRSetting()[2] * 1000000)) {
                    for (double pglfdr = Math.round(getLinkFDRSetting()[0] * 1000000); pglfdr <= Math.round(getLinkFDRSetting()[1] * 1000000); pglfdr += Math.round(getLinkFDRSetting()[2] * 1000000)) {
                        for (double pgpfdr = Math.round(getPpiFDRSetting()[0] * 1000000); pgpfdr <= Math.round(getPpiFDRSetting()[1] * 1000000); pgpfdr += Math.round(getPpiFDRSetting()[2] * 1000000)) {
                            if (update.stopped()) {
                                return result;
                            }
                            update.setCurrent(psmfdr / 1000000, pepfdr / 1000000, pgfdr / 1000000, pglfdr / 1000000, pgpfdr / 1000000);
                            String fdr_basename;
                            if (getPsmFDRSetting()[0] == getPsmFDRSetting()[1]
                                    && getPeptidePairFDRSetting()[0] == getPeptidePairFDRSetting()[1]
                                    && getProteinGroupFDRSetting()[0] == getProteinGroupFDRSetting()[1]
                                    && getLinkFDRSetting()[0] == getLinkFDRSetting()[1]
                                    && getPpiFDRSetting()[0] == getPpiFDRSetting()[1]) {
                                fdr_basename = baseName;

                            } else {
                                fdr_basename = baseName + "_" + String.format(format, psmfdr / 1000000.0) + "_"
                                        + String.format(format, pepfdr / 1000000.0) + "_"
                                        + String.format(format, pgfdr / 1000000.0) + "_"
                                        + String.format(format, pglfdr / 1000000.0) + "_"
                                        + String.format(format, pgpfdr / 1000000.0) + "_"
                                        + String.format(format, getSafetyFactorSetting()) + "_"
                                        + isIgnoreGroupsSetting();
                            }

                            String testfile = path + "/" + fdr_basename + "_summary.";

                            Logger.getLogger(this.getClass().getName()).log(Level.INFO, "next " + fdr_basename);

                            if (!(new File(testfile + "csv").exists() || new File(testfile + "txt").exists())) {
                                Logger.getLogger(this.getClass().getName()).log(Level.INFO, "Calculating:\n"
                                        + "\npsmFDR:              " + String.format(format, psmfdr / 1000000.0)
                                        + "\nPeptidePairFDR:      " + String.format(format, pepfdr / 1000000.0)
                                        + "\nProteinGroupFDR:     " + String.format(format, pgfdr / 1000000.0)
                                        + "\nProteinGroupLinkFDR: " + String.format(format, pglfdr / 1000000.0)
                                        + "\nProteinGroupPairFDR: " + String.format(format, pgpfdr / 1000000.0)
                                        + "\nReport-Factor:       " + String.format(format, getSafetyFactorSetting())
                                        + "\nIgnore Groups:       " + isIgnoreGroupsSetting());
                                FDRSettingsImpl s = new FDRSettingsImpl();
                                s.setAll(settings);
                                //s.BoostingSteps = 4;
                                s.PSMFDR = psmfdr / 1000000;
                                s.PeptidePairFDR = pepfdr / 1000000;
                                s.ProteinGroupFDR = pgfdr / 1000000;
                                s.ProteinGroupLinkFDR = pglfdr / 1000000;
                                s.ProteinGroupPairFDR = pgpfdr / 1000000;
                                if (settings.doOptimize() == null) {
                                    result = this.calculateFDR(s, true);
                                } else {
                                    final MaximizingUpdate maxUpdate = new MaximizingUpdate() {
                                        @Override
                                        public void setStatus(MaximisingStatus state) {
                                            update.setStatus(state);
                                        }

                                        @Override
                                        public void setStatusText(String text) {
                                            update.setStatusText(text);
                                            System.err.println(text);
                                        }

                                        @Override
                                        public void reportError(String text, Exception ex) {
                                            Logger.getLogger(this.getClass().getName()).log(Level.SEVERE, text, ex);
                                            update.reportError(text, ex);
                                            return;
                                        }
                                    };
                                    if (s.getBoostMode() == FDRSettings.BoostMode.SELFBETWEEN
                                            && (settings.doOptimize() == OfflineFDR.FDRLevel.PROTEINGROUPLINK || settings.doOptimize() == OfflineFDR.FDRLevel.PROTEINGROUPPAIR)) {
                                        DualMaximisingStatus m = this.maximiseDualSelfBetween(s, settings.doOptimize(), maxUpdate);
                                        result = m.result;
                                    } else {
                                        MaximisingStatus m = this.maximise(s, settings.doOptimize(), s.getBoostMode() == FDRSettings.BoostMode.BETWEEN, maxUpdate);
                                        result = m.result;
                                    }
                                }

                                Logger.getLogger(this.getClass().getName()).log(Level.INFO, "PATH: " + path);
                                Logger.getLogger(this.getClass().getName()).log(Level.INFO, "fdr_basename: " + fdr_basename);
                                Logger.getLogger(this.getClass().getName()).log(Level.INFO, "Seperator: " + seperator);

                                Logger.getLogger(this.getClass().getName()).log(Level.INFO, "Result-summary:" + summaryString(result));

                                writeFiles(path, fdr_basename, seperator, result, false);
                            } else {
                                Logger.getLogger(this.getClass().getName()).log(Level.INFO, fdr_basename + "skipped");

                            }

                        }

                    }

                }

            }

        }
        update.setComplete();
        return result;
    }

    public void calculatePSMFDR(boolean setElementFDR, boolean ignoreGroups, FDRResult result, FDRSettings settings) {
        boolean groupByHasInternal = false;
        //boolean groupByCharge4plus = true;
        FDRResultLevel<PSM> GroupedFDRs = new FDRResultLevel<PSM>();
        GroupedFDRs.isDirectional = false;
        FDRResultLevel<PSM> GroupedFDRsS = new FDRResultLevel<PSM>();
        GroupedFDRsS.isDirectional = false;
        reset();
        result.setUniquePSMs(settings.filterToUniquePSM());
        double minScore = settings.minScore();

        protpairToID = new HashMap<>();
        protpairToSize = new HashMap<>();
        Collection<PSM> inputPSM;
        ArrayList<PSM> allPSM = null;
        if (getPrefilteredPSMs() == null) {
            allPSM = new ArrayList<>(getAllPSMs());
        } else {
            allPSM = new ArrayList<>(getPrefilteredPSMs());
        }

        // Sequential self/between boost: restrict to the requested crosslink class
        if (settings.getCrosslinkTypeFilter() == FDRSettings.CrosslinkType.SELF) {
            allPSM.removeIf(p -> !(p.isInternal() || p.isLinear()));
        } else if (settings.getCrosslinkTypeFilter() == FDRSettings.CrosslinkType.BETWEEN) {
            allPSM.removeIf(p -> !p.isBetween());
        }

        if (settings.getMinPeptideFragmentsFilter() > 0) {
            PSMFilter f = new SingleSubScoreFilter("MinFragments", settings.getMinPeptideFragmentsFilter(), true);
            allPSM = f.filter(allPSM);
        }

        if (settings.getMinPeptideCoverageFilter() > 0) {
            PSMFilter f = new SingleSubScoreFilter("minPepCoverage", settings.getMinPeptideCoverageFilter(), true);
            allPSM = f.filter(allPSM);
        }

        if (settings.getMinDeltaScoreFilter() > 0) {
            PSMFilter f = new DeltaScorePercentFilter(settings.getMinDeltaScoreFilter());
            allPSM = f.filter(allPSM);
        }

        if (settings.combineScoreAndDelta()) {
            for (PSM p : allPSM) {
                p.setScore((p.getOriginalScore() + p.getDeltaScore()) / 2);
            }
        }

        if (settings.getMaxProteinAmbiguity() > 0 && settings.getMinPeptideLength() == 0) {
            inputPSM = new ArrayList<PSM>(allPSM.size());
            for (PSM p : allPSM) {
                if (p.getScore() >= minScore && p.getPeptide1().getProteins().size() <= settings.getMaxProteinAmbiguity()
                        && p.getPeptide2().getProteins().size() <= settings.getMaxProteinAmbiguity()
                        && (p.peptidesWithStubs >= settings.getMinPeptideStubFilter())
                        && (p.peptidesWithDoublets >= settings.getMinPeptideDoubletFilter())
                        ) {
                    inputPSM.add(p);
                }
            }
        } else if (settings.getMaxProteinAmbiguity() > 0 && settings.getMinPeptideLength() > 0) {
            inputPSM = new ArrayList<PSM>(allPSM.size());
            for (PSM p : allPSM) {
                Peptide pep1 = p.getPeptide1();
                Peptide pep2 = p.getPeptide2();

                if (p.getScore() >= minScore && pep1.getProteins().size() <= settings.getMaxProteinAmbiguity()
                        && pep2.getProteins().size() <= settings.getMaxProteinAmbiguity()
                        && (p.peptidesWithStubs >= settings.getMinPeptideStubFilter())
                        && (p.peptidesWithDoublets >= settings.getMinPeptideDoubletFilter())
                        && (pep1 == Peptide.NOPEPTIDE || pep1.length() >= settings.getMinPeptideLength() || (pep1.length() == 1 && pep1.getSequence().startsWith("X")))
                        && (pep2 == Peptide.NOPEPTIDE || pep2.length() >= settings.getMinPeptideLength() || (pep2.length() == 1 && pep2.getSequence().startsWith("X")))) {
                    inputPSM.add(p);
                }
            }
        } else if (settings.getMinPeptideLength() > 0) {
            inputPSM = new ArrayList<PSM>(allPSM.size());
            for (PSM p : allPSM) {
                if (p.getScore() >= minScore
                        && (p.peptidesWithStubs >= settings.getMinPeptideStubFilter())
                        && (p.peptidesWithDoublets >= settings.getMinPeptideDoubletFilter())
                    ) {
                    Peptide pep1 = p.getPeptide1();
                    Peptide pep2 = p.getPeptide2();

                    if ((pep1 == Peptide.NOPEPTIDE || pep1.length() >= settings.getMinPeptideLength() || (pep1.length() == 1 && pep1.getSequence().startsWith("X")))
                            && (pep2 == Peptide.NOPEPTIDE || pep2.length() >= settings.getMinPeptideLength() || (pep2.length() == 1 && pep2.getSequence().startsWith("X")))) {
                        inputPSM.add(p);
                    }
                }
            }
        } else {
            inputPSM = new ArrayList<PSM>(allPSM.size());
            for (PSM p : allPSM) {
                if (p.getScore() >= minScore
                        && (p.peptidesWithStubs >= settings.getMinPeptideStubFilter())
                        && (p.peptidesWithDoublets >= settings.getMinPeptideDoubletFilter())
                        ) {
                    inputPSM.add(p);
                }
            }
        }

//        if (filterUnique) {
//            SelfAddHashSet<PSM> uniquePSM = new SelfAddHashSet<PSM>();
//            for (PSM psm : inputPSM) 
//                uniquePSM.add(new  UniquePSM(psm));
//            inputPSM = new ArrayList<PSM>(uniquePSM);
//        }
        // filter to unique PSMs
        if (settings.filterToUniquePSM()) {
            HashMap<String, PSM> uniquePSM = filterPSMToUnique(inputPSM);
            inputPSM = new ArrayList<PSM>(uniquePSM.values());
        }

        if (settings.filterConsecutivePeptides()) {
            ArrayList<PSM> nonconsecutives = new ArrayList<>();
            for (PSM psm : inputPSM) {
                if (!psm.isConsecutive()) {
                    nonconsecutives.add(psm);
                }
            }
            inputPSM = nonconsecutives;
        }

//        for (PSM pp : inputPSM) {
//            pp.setFDRGroup(pp.getFDRGroup()+" z"+pp.getCharge());
//        }
        result.setInput(inputPSM);
        result.setMinPeptideLength(settings.getMinPeptideLength());
        result.setMaximumProteinAmbiguity(settings.getMaxProteinAmbiguity());
        result.setMaximumLinkAmbiguity(settings.getMaxLinkAmbiguity());

        if (settings.getGroupByCrosslinkerStubs()) {
            for (PSM p : inputPSM) {
                int gr = 0;
                if (p.peptidesWithStubs > 1) {
                    gr = 1;
                }
                if (p.peptidesWithDoublets > 0) {
                    gr++;
                }
                if (gr == 0) {
                    p.addNegativeGrouping("no stub support");
                } else if (gr > 1) {
                    p.addPositiveGrouping("high stub support");
                }
            }
        } else {
            for (PSM p : inputPSM) {
                if (p.getNegativeGrouping() != null) {
                    p.getNegativeGrouping().remove("no stub support");
                    if (p.getNegativeGrouping().size() == 0) {
                        p.setNegativeGrouping(null);
                    }
                }
                if (p.getPositiveGrouping() != null) {
                    p.getPositiveGrouping().remove("high stub support");
                    if (p.getPositiveGrouping().size() == 0) {
                        p.setPositiveGrouping(null);
                    }
                }
            }
        }

        this.calc.fdr(settings.getPSMFDR(), settings, inputPSM, GroupedFDRs, targetPepDBSize, decoyPepDBSize, 1, ignoreGroups, setElementFDR, settings.psmLocalFDR(), settings.isGroupByPSMCount());

        if (groupByHasInternal) {

            HashSet<ProteinGroup> internal = new HashSet<>();
            for (PSM pp : GroupedFDRs) {
                if (pp.isInternal()) {
                    internal.add(pp.getProteinGroup1());
                    internal.add(pp.getProteinGroup1().decoyComplement());
                    internal.add(pp.getProteinGroup2());
                    internal.add(pp.getProteinGroup2().decoyComplement());
                }
            }

            for (PSM pp : inputPSM) {
                if (pp.isBetween()
                        && internal.contains(pp.getProteinGroup1())
                        && internal.contains(pp.getProteinGroup2())) {
                    pp.setFDRGroup(pp.getFDRGroup() + " int_support");
                }
            }
            calc.fdr(settings.getPSMFDR(), settings, inputPSM, GroupedFDRs, targetPepDBSize, decoyPepDBSize, 1, ignoreGroups, setElementFDR, settings.psmLocalFDR(), settings.isGroupByPSMCount());
            GroupedFDRs = GroupedFDRsS;
        }

        for (SubGroupFdrInfo rl : GroupedFDRs.getGroups()) {
            if (rl.didntPassCheck != null) {
                result.getExcludedGroups().add("PSM -> " + rl.fdrGroup + "(" + rl.didntPassCheck + ")");
            }
        }

        result.setPsmFDR(GroupedFDRs);

//        return GroupedFDRs;
    }

    protected HashMap<String, PSM> filterPSMToUnique(Collection<PSM> inputPSM) {
        HashMap<String, PSM> uniquePSM = new HashMap<String, PSM>();
        for (PSM psm : inputPSM) {
            String key = psm.getPeptide1().getSequence() + "_!xl!_"
                    + psm.getPeptide2().getSequence() + "_!xl!_"
                    + psm.getPeptideLinkSite1() + "_!xl!_"
                    + psm.getPeptideLinkSite2() + "_!xl!_"
                    + psm.getPeptide1().isDecoy() + "_!xl!_"
                    + psm.getPeptide2().isDecoy() + "_!xl!_"
                    + psm.getCharge();
            // do we have already something under this key?
            PSM stored = uniquePSM.get(key);
            if (stored != null) {
                // yes
                if (stored.getScore() < psm.getScore()) {
                    // new psm has higher score -> it will be the reprentative one
                    uniquePSM.put(key, psm);
                    // register the previous psm
                    psm.represents(stored);
                } else {
                    // lower score so it will be represented by the stored one
                    stored.represents(psm);
                }
            } else if (!isPsm_directional()) {
                // we need to check the inverse key as well
                key = psm.getPeptide2().getSequence() + "_!xl!_"
                        + psm.getPeptide1().getSequence() + "_!xl!_"
                        + psm.getPeptideLinkSite2() + "_!xl!_"
                        + psm.getPeptideLinkSite1() + "_!xl!_"
                        + psm.getPeptide2().isDecoy() + "_!xl!_"
                        + psm.getPeptide1().isDecoy() + "_!xl!_"
                        + psm.getCharge();
                stored = uniquePSM.get(key);
                if (stored != null) {
                    if (stored.getScore() < psm.getScore()) {
                        // new psm has higher score -> it will be the reprentative one
                        uniquePSM.put(key, psm);
                        // register the previous psm
                        psm.represents(stored);
                    } else {
                        // lower score so it will be represented by the stored one
                        stored.represents(psm);
                    }
                } else {
                    uniquePSM.put(key, psm);
                }
            } else {
                uniquePSM.put(key, psm);
            }
        }
        return uniquePSM;
    }

    //public void calculatePeptidePairFDR(double fdr, double safetyFactor, boolean ignoreGroups, boolean setElementFDR, FDRResult result, boolean directional) {
    public void calculatePeptidePairFDR(boolean setElementFDR, FDRResult result, FDRSettings settings, boolean ignoreGroups) {

        if (result.getPsmFDR() != null) {
            for (PSM pp : result.getPsmFDR()) {
                pp.setFdrPeptidePair(null);
                pp.setFdrProteinGroup(null);
            }
        }

        if (result.getPeptidePairFDR() != null) {
            for (PeptidePair pp : result.getPeptidePairFDR()) {
                pp.setFdrLink(null);
                pp.setFdrProteinGroup(null);
            }
            result.getPeptidePairFDR().clear();
        }

        if (result.getProteinGroupLinkFDR() != null) {
            for (ProteinGroupLink l : result.getProteinGroupLinkFDR()) {
                l.setFdrPPI(null);
            }
            result.getProteinGroupLinkFDR().clear();
        }
        if (result.getProteinGroupFDR() != null) {
            result.getProteinGroupFDR().clear();
        }
        if (result.getProteinGroupPairFDR() != null) {
            result.getProteinGroupPairFDR().clear();
        }

        FDRResultLevel<PSM> psms = result.getPsmFDR();
        FDRResultLevel<PeptidePair> GroupedFDRs = new FDRResultLevel<PeptidePair>();
        GroupedFDRs.isDirectional = settings.isPeptidePairDirectional();

        SelfAddHashSet<PeptidePair> psmPeps = new SelfAddHashSet<PeptidePair>();
        if (!GroupedFDRs.isDirectional) {
            for (PSM psm : psms.filteredResults()) {
                psmPeps.register(psm.getPeptidePair());
            }
        } else {
            for (PSM psm : psms.filteredResults()) {
                DirectionalPeptidePair dpp = new DirectionalPeptidePair(psm);
                psmPeps.register(dpp);
            }
        }
        if (groupPepPairByHasInternal) {
            HashSet<ProteinGroup> internal = new HashSet<>();
            for (PeptidePair pp : psmPeps) {
                if (pp.isInternal()) {
                    internal.add(pp.getProteinGroup1());
                    internal.add(pp.getProteinGroup1().decoyComplement());
                    internal.add(pp.getProteinGroup2());
                    internal.add(pp.getProteinGroup2().decoyComplement());
                }
            }

            for (PeptidePair pp : psmPeps) {
                if (pp.isBetween()
                        && internal.contains(pp.getProteinGroup1())
                        && internal.contains(pp.getProteinGroup2())) {
                    pp.setFDRGroup(pp.getFDRGroup() + " int_support");
                }
            }
        }

        this.calc.fdr(settings.getPeptidePairFDR(), settings, psmPeps, GroupedFDRs, targetPepDBSize, decoyPepDBSize, 1, ignoreGroups, setElementFDR, settings.peppairLocalFDR(), settings.isGroupByPSMCount());

        for (SubGroupFdrInfo rl : GroupedFDRs.getGroups()) {
            if (rl.didntPassCheck != null) {
                result.getExcludedGroups().add("PeptidePair -> " + rl.fdrGroup + "(" + rl.didntPassCheck + ")");
            }
        }

        result.setPeptidePairFDR(GroupedFDRs);
    }

    public HashSet<ProteinGroup> getProteinGroupsWithMISupport(FDRResult result){
        HashSet<Peptide> var_mod_peps=new HashSet<>();
        HashSet<AminoAcid> allvarmods = new HashSet<>();
        Collection<PSM> no_cross_pep = allPSMs;
        HashSet<ProteinGroup> modSupportedProtGroup = new HashSet<>();
        ArrayList<PSM> cross_pep = new ArrayList<>();
        
        Iterator<String> xlIter = foundCrossLinker.keySet().iterator();
        
        
        for (String xl : foundCrossLinker.keySet()) {
            if (xl.trim().length()>0) {
                String xlmod = xl.toLowerCase();
                ArrayList<PSM> no_cross_pept_current = new ArrayList<>();
                for (PSM p :no_cross_pep) {
                    // non-covalent matches give no self support (isInternal is true for two peptides of one protein)
                    if ((p.isLinear() && p.getPeptide1().getSequence().contains(xlmod)) || (p.isInternal() && !p.isNonCovalent())) {
                        p.setHasXLMods(true);
                        cross_pep.add(p);
                        p.getProteinGroup1().setXLModSupport(true);
                        modSupportedProtGroup.add(p.getProteinGroup1());
                        modSupportedProtGroup.add(p.getProteinGroup1().decoyComplement());
                    } else {
                        no_cross_pept_current.add(p);
                    }
                }
                no_cross_pep = no_cross_pept_current;
            }
        }
        return modSupportedProtGroup;
    }
    
    public void calculateProteinGroupFDR(boolean ignoreGroups, boolean setElementFDR, FDRSettings settings, FDRResult result) {

        FDRResultLevel<PeptidePair> peps = result.getPeptidePairFDR();
        FDRResultLevel<ProteinGroup> GroupedFDRs = new FDRResultLevel<ProteinGroup>();
        GroupedFDRs.isDirectional = false;

//        protFDRGroupsInput = new HashMap<Integer, Integer>();
//        nextFdrProteinGroup = new HashMap<Integer, Double>();
//        countFdrProteinGroup = new HashMap<Integer, Integer>();

        SelfAddHashSet<ProteinGroup> pepProteinGroups = new SelfAddHashSet<ProteinGroup>();
//        joinSubFDRInfos(GroupedFDRs, true);
//        SubGroupFdrInfo<PeptidePair> joined = peps.get(-1);
        CountOccurence<String> fdrgroups = new CountOccurence<String>();

        int maxAmbiguity = settings.getMaxProteinAmbiguity();
        // non-covalent peptide pairs give no support to protein groups (as for links and PPIs):
        // they do not get a protein group a score, support flags or a place in the protein group FDR
        if (maxAmbiguity == 0) {
            for (PeptidePair pp : peps.filteredResults()) {
                if (pp.isNonCovalent()) {
                    continue;
                }
                Peptide p = pp.getPeptide1();
                if (p != Peptide.NOPEPTIDE) {
                    ProteinGroup pg = p.getProteinGroup();
                        pg.addPeptidePair(pp);
                        pepProteinGroups.register(pg);
                }
                p = pp.getPeptide2();

                if (p != Peptide.NOPEPTIDE) {
                    ProteinGroup pg = p.getProteinGroup();
                        pg.addPeptidePair(pp);
                        pepProteinGroups.register(pg);
                }
            }
        } else {
            for (PeptidePair pp : peps.filteredResults()) {
                if (pp.isNonCovalent()) {
                    continue;
                }

                Peptide p = pp.getPeptide1();
                if (p != Peptide.NOPEPTIDE) {
                    ProteinGroup pg = p.getProteinGroup();
                    if (pg.size() <= maxAmbiguity) {
                        pg.addPeptidePair(pp);
                        pepProteinGroups.register(pg);
                    }
                }
                p = pp.getPeptide2();
                if (p != Peptide.NOPEPTIDE) {
                    ProteinGroup pg = p.getProteinGroup();
                    if (pg.size() <= maxAmbiguity) {
                        pg.addPeptidePair(pp);
                        pepProteinGroups.register(pg);
                    } 
                }
            }
        }
        if (settings.filterBySelfAndMono()) {
            pepProteinGroups.retainAll(getProteinGroupsWithMISupport(result));
            ignoreGroups = true;
        }
        // Sequential self/between boost round 2: clear self-support flags for protein groups that
        // did not survive round 1's full pipeline (link/PPI FDR). Survivors already carry the
        // correct flags from data loading; groups that never validated via self-links get cleared.
        if (selfSupportedProteinGroups != null) {
            for (ProteinGroup pg : pepProteinGroups) {
                if (!selfSupportedProteinGroups.contains(pg)) {
                    pg.setInternalSupport(false);
                    pg.setXLModSupport(false);
                    pg.setLinearSupport(false);
                }
            }
        }
        for (ProteinGroup pg : pepProteinGroups) {
            fdrgroups.add(pg.getFDRGroup());
        }

        if (pepProteinGroups.size() < 10 && settings.getProteinGroupFDR() < 1) {
            result.setProteinGroupFDR(GroupedFDRs);
            return;
        }

        if (settings.getMinProteinPepCount() > 1) {
            filterListByPeptideSuport(pepProteinGroups, settings.getMinProteinPepCount());
        }
        if (settings.getScoreTopNAggregate() != null){
            Integer topN = settings.getScoreTopNAggregate(); 
            for (ProteinGroup pg : pepProteinGroups) {
                pg.setScore(pg.getScore(topN));
            }
        }
        
        //Logger.getLogger(this.getClass().getName()).log(Level.INFO, "ProteinGroup fdr " + pepProteinGroups.size() + " Groups as Input.");
        FDRSettingsImpl pgsettings = new FDRSettingsImpl(settings);
        pgsettings.setMinTD(Math.max(10, pgsettings.getMinTD()));
        pgsettings.ignoreValidityChecks(false);
        this.calc.fdr(settings.getProteinGroupFDR(), pgsettings, pepProteinGroups, GroupedFDRs, targetProtDBSize, decoyProtDBSize, settings.getMinProteinPepCount(), ignoreGroups, setElementFDR, settings.protLocalFDR(), false);

        for (SubGroupFdrInfo rl : GroupedFDRs.getGroups()) {
            if (rl.didntPassCheck != null) {
                result.getExcludedGroups().add("ProteinGroup -> " + rl.fdrGroup + "(" + rl.didntPassCheck + ")");
            }
        }

        result.setProteinGroupFDR(GroupedFDRs);
//        fdrProteinGroups = fdr(fdr, safetyFactor, pepProteinGroups, nextFdrProteinGroup, protFDRGroupsInput, countFdrProteinGroup, tCountMod, dCountMod, minPepCount, ignoreGroups, setElementFDR);

    }

    public void calculateLinkFDR(boolean ignoreGroups, boolean setElementFDR, FDRSettings settings, FDRResult result) {
        Integer topN = settings.getScoreTopNAggregate();

        if (result.getProteinGroupLinkFDR() != null) {
            for (ProteinGroupLink l : result.getProteinGroupLinkFDR()) {
                l.setFdrPPI(null);
            }
            result.getProteinGroupLinkFDR().clear();
        }
        if (result.getProteinGroupPairFDR() != null) {
            result.getProteinGroupPairFDR().clear();
        }
//        linkFDRGroupsInput = new HashMap<Integer, Integer>();
//        nextFdrLink = new HashMap<Integer, Double>();
//        countFdrLink = new HashMap<Integer, Integer>();
        FDRResultLevel<ProteinGroupLink> GroupedFDRs = new FDRResultLevel<ProteinGroupLink>();
        GroupedFDRs.isDirectional = settings.isLinkDirectional();
        SelfAddHashSet<ProteinGroupLink> pepLinks = new SelfAddHashSet<ProteinGroupLink>();
        int maxAmbiguity = settings.getMaxLinkAmbiguity();
        if (settings.isLinkDirectional()) {
            if (maxAmbiguity == 0) {
                for (PeptidePair pp : result.getPeptidePairFDR().filteredResults()) {

                    if (!(pp.isLinear() || pp.isNonCovalent()) || pp.isLoop()) {
                        ProteinGroupDirectionalLink dl = new ProteinGroupDirectionalLink(pp);
                        pp.setFdrLink(pepLinks.register(dl));
                    }

                }
            } else {

                for (PeptidePair pp : result.getPeptidePairFDR().filteredResults()) {

                    if (!(pp.isLinear() || pp.isNonCovalent()) || pp.isLoop()) {
                        ProteinGroupDirectionalLink dl = new ProteinGroupDirectionalLink(pp);
                        if (dl.getAmbiguity() <= maxAmbiguity) {
                            pp.setFdrLink(pepLinks.register(dl));
                        }
                    }

                }

            }

        } else {
            if (maxAmbiguity == 0) {
                int inpeps = 0;
                for (PeptidePair pp : result.getPeptidePairFDR().filteredResults()) {
                    if (!(pp.isLinear() || pp.isNonCovalent())) {
                        pp.setFdrLink(pepLinks.register(pp.getLink()));
                    }
                }
                Logger.getLogger(this.getClass().getName()).log(Level.FINER, "Peps forwarded to links:{0}", inpeps);
            } else {
                for (PeptidePair pp : result.getPeptidePairFDR().filteredResults()) {
                    if (!(pp.isLinear() || pp.isNonCovalent()) || pp.isLoop()) {
                        ProteinGroupLink l = pp.getLink();
                        if (l.getAmbiguity() <= maxAmbiguity) {
                            pp.setFdrLink(pepLinks.register(pp.getLink()));
                        }
                    }
                }
            }
        }

        if (topN != null) {
            for (ProteinGroupLink l : pepLinks) {
                l.setScore(l.getScore(topN));
            }
        }

        this.calc.fdr(settings.getProteinGroupLinkFDR(), settings, pepLinks, GroupedFDRs, targetLinkDBSize, decoyLinkDBSize, settings.getMinLinkPepCount(), ignoreGroups, setElementFDR, settings.linkLocalFDR(), settings.isGroupByPSMCount());

        if (groupLinksByHasInternal) {
            HashSet<ProteinGroup> internal = new HashSet<>();
            for (ProteinGroupLink pgl : GroupedFDRs) {
                if (pgl.isInternal()) {
                    internal.add(pgl.getProteinGroup1());
                    internal.add(pgl.getProteinGroup1().decoyComplement());
                    internal.add(pgl.getProteinGroup2());
                    internal.add(pgl.getProteinGroup2().decoyComplement());
                }
            }

            for (ProteinGroupLink pgl : pepLinks) {
                if (pgl.isBetween()
                        && internal.contains(pgl.getProteinGroup1())
                        && internal.contains(pgl.getProteinGroup2())) {
                    pgl.setFDRGroup(pgl.getFDRGroup() + " int_support");
                }
            }
            FDRResultLevel<ProteinGroupLink> GroupedFDRs2 = new FDRResultLevel<ProteinGroupLink>();
            GroupedFDRs2.isDirectional = settings.isLinkDirectional();
            this.calc.fdr(settings.getProteinGroupLinkFDR(), settings, pepLinks, GroupedFDRs2, targetLinkDBSize, decoyLinkDBSize, settings.getMinLinkPepCount(), ignoreGroups, setElementFDR, settings.linkLocalFDR(), settings.isGroupByPSMCount());
            GroupedFDRs = GroupedFDRs2;
        }

        for (SubGroupFdrInfo rl : GroupedFDRs.getGroups()) {
            if (rl.didntPassCheck != null) {
                result.getExcludedGroups().add("ResiduePair -> " + rl.fdrGroup + "(" + rl.didntPassCheck + ")");
            }
        }
        
        result.setProteinGroupLinkFDR(GroupedFDRs);

//        fdrProtainGroupLinks = fdr(fdr, safetyFactor, pepLinks, nextFdrLink, linkFDRGroupsInput, countFdrLink, targetPepDBSize, decoyPepDBSize, minPepCount, ignoreGroups, setElementFDR);
    }

    protected void filterListByPeptideSuport(Collection<? extends AbstractFDRElement> list, int min) {
        ArrayList<AbstractFDRElement> remove = new ArrayList<>();
        for (AbstractFDRElement element : list) {
            if (element.getPeptidePairs().size() < min) {
                remove.add(element);
            }
        }
        list.removeAll(remove);
    }

    public void calculateProteinGroupPairFDR(boolean ignoreGroups, boolean setElementFDR, FDRSettings settings, FDRResult result) {

        int groupByMinPepSupport = 0;
        boolean directional = settings.isPPIDirectional();
        int maxAmbiguity = settings.getMaxProteinAmbiguity();
        int minPepCount = settings.getMinPPIPepCount();
        Integer topN = settings.getScoreTopNAggregate();

        FDRResultLevel<ProteinGroupPair> GroupedFDRs = new FDRResultLevel<ProteinGroupPair>();
        GroupedFDRs.isDirectional = directional;

        SelfAddHashSet<ProteinGroupPair> linkPPIs = new SelfAddHashSet<ProteinGroupPair>();

        if (maxAmbiguity == 0) {
            if (directional) {
                for (ProteinGroupLink l : result.getProteinGroupLinkFDR().filteredResults()) {
                    ProteinGroupDirectionalPair dpp = new ProteinGroupDirectionalPair(l);
                    l.setFdrPPI(linkPPIs.register(dpp));
                }
            } else {
                for (ProteinGroupLink l : result.getProteinGroupLinkFDR().filteredResults()) {
                    l.setFdrPPI(linkPPIs.register(l.getProteinGroupPair()));
                }

            }

        } else {

            if (directional) {
                for (ProteinGroupLink l : result.getProteinGroupLinkFDR().filteredResults()) {

                    if (l.getProteins().size() - 1 <= maxAmbiguity) {
                        ProteinGroupDirectionalPair dpp = new ProteinGroupDirectionalPair(l);
                        linkPPIs.register(dpp);
                    }

                }
            } else {
                for (ProteinGroupLink l : result.getProteinGroupLinkFDR().filteredResults()) {

                    if (l.getProteins().size() - 1 <= maxAmbiguity) {
                        linkPPIs.register(l.getProteinGroupPair());
                    }

                }
            }

        }

        if (groupPPIByHasInternal) {

            HashSet<ProteinGroup> internal = new HashSet<>();
            for (ProteinGroupPair ppi : linkPPIs) {
                if (ppi.isInternal()) {
                    internal.add(ppi.getProtein1());
                    internal.add(ppi.getProtein1().decoyComplement());
                    internal.add(ppi.getProtein2());
                    internal.add(ppi.getProtein2().decoyComplement());
                }
            }
            for (ProteinGroupPair ppi : linkPPIs) {
                if (ppi.isBetween()
                        && internal.contains(ppi.getProtein1())
                        && internal.contains(ppi.getProtein2())) {
                    ppi.setFDRGroup(ppi.getFDRGroup() + " int_support");
                }
            }
        }

        if (topN != null) {
            for (ProteinGroupPair ppi : linkPPIs) {
                ppi.setScore(ppi.getScore(topN));
            }
        }

        this.calc.fdr(settings.getProteinGroupPairFDR(), settings, linkPPIs, GroupedFDRs, targetProtDBSize, decoyProtDBSize, minPepCount, ignoreGroups, setElementFDR, settings.ppiLocalFDR(), false);

        for (SubGroupFdrInfo rl : GroupedFDRs.getGroups()) {
            if (rl.didntPassCheck != null) {
                result.getExcludedGroups().add("ProteinGroupPair -> " + rl.fdrGroup + "(" + rl.didntPassCheck + ")");
            }
        }

        result.setProteinGroupPairFDR(GroupedFDRs);
    }

    public void filterFDRLinksByFDRProteinGroupPairs(FDRResult result) {

        HashedArrayList<ProteinGroupLink> keep = new HashedArrayList<ProteinGroupLink>();
        for (ProteinGroupPair pp : result.getProteinGroupPairFDR().filteredResults()) {
            keep.addAll(pp.getLinks());
        }
        result.getProteinGroupLinkFDR().retainAll(keep);

    }

    public void filterFDRPeptidePairsByFDRProteinGroupLinks(FDRResult result) {

//        SubGroupFdrInfo<ProteinGroupLink> pgl = joinSubFDRInfos(result.proteinGroupLinkFDR, true) ;
//        SubGroupFdrInfo<PeptidePair> pps = joinSubFDRInfos(result.peptidePairFDR, true) ;
        long start = System.currentTimeMillis();
        HashedArrayList<PeptidePair> keep = new HashedArrayList<PeptidePair>();
        int count = 0;
        int countPeps = 0;
        int total = result.getProteinGroupLinkFDR().size();
        for (ProteinGroupLink l : result.getProteinGroupLinkFDR().filteredResults()) {
            count++;
            countPeps+=l.getPeptidePairs().size();
            if (count % 10000 == 0 && System.currentTimeMillis() - start > 5000) {
                Logger.getLogger(this.getClass().getName()).log(Level.FINEST, (count * 100f / total) + "% filterFDRPeptidePairsByFDRProteinGroupLinks (" +count + " links, "+ countPeps + " pep-pairs)");
                start = System.currentTimeMillis();
            }
            keep.addAll(l.getPeptidePairs());
        }
        // keep all linear and non-covalent peptide pairs - as these can not be affected by the residues and protein pairs
        for (PeptidePair pp : result.getPeptidePairFDR()) {
            if (pp.isLinear() || pp.isNonCovalent()) {
                keep.add(pp);
            }
        }
        Logger.getLogger(this.getClass().getName()).log(Level.FINER, count + " links result in "+ countPeps + " PepPairs)");

        
        result.getPeptidePairFDR().retainAll(keep);
    }

    public void filterFDRPeptidePairsByFDRProteinGroups(FDRResult result) {
//        SubGroupFdrInfo<ProteinGroup> pg = joinSubFDRInfos(result.proteinGroupFDR, true) ;
//        SubGroupFdrInfo<PeptidePair> pps = joinSubFDRInfos(result.peptidePairFDR, true) ;

        HashedArrayList<PeptidePair> keep = new HashedArrayList<PeptidePair>();
        // turn proteinsgroups into a hashset of hashed accessionlists
        HashSet<HashSet<String>> accessionSet = new HashSet<>(result.getProteinGroupFDR().size());
        for (ProteinGroup pg : result.getProteinGroupFDR().filtered()) {
            accessionSet.add(pg.accessionsSet());
        }
        
        for (PeptidePair pp : result.getPeptidePairFDR().filteredResults()) {
            if (accessionSet.contains(pp.getPeptide1().getProteinGroup().accessionsSet()))
                if (!(pp.isLinear() || pp.isLoop())) {
                    if (accessionSet.contains(pp.getPeptide2().getProteinGroup().accessionsSet())) {
                        pp.setFdrProteinGroup(result.getProteinGroupFDR().filteredGet(pp.getPeptide1().getProteinGroup()));
                        pp.setFdrProteinGroup(result.getProteinGroupFDR().filteredGet(pp.getPeptide2().getProteinGroup()));
                        keep.add(pp);
                    }
                } else {
                    pp.setFdrProteinGroup(result.getProteinGroupFDR().filteredGet(pp.getPeptide1().getProteinGroup()));
                    keep.add(pp);
                }
        }
//        for (ProteinGroup pg : result.proteinGroupFDR.filteredResults()) {
//            keep.addAll(pg.getPeptidePairs());
//        }
        result.getPeptidePairFDR().retainAll(keep);
    }

    public void filterFDRProteinGroupsByFDRPeptidePairs(FDRResult result) {
        HashedArrayList<ProteinGroup> keep = new HashedArrayList<ProteinGroup>();

        for (PeptidePair pp : result.getPeptidePairFDR().filteredResults()) {
            keep.add(pp.getProteinGroup1());
            keep.add(pp.getProteinGroup2());
        }

        result.getProteinGroupFDR().retainAll(keep);
    }

    public void filterFDRPSMByFDRPeptidePairs(FDRResult result) {
//        SubGroupFdrInfo<PSM> psms = joinSubFDRInfos(result.psmFDR, true) ;
//        SubGroupFdrInfo<PeptidePair> pps = joinSubFDRInfos(result.peptidePairFDR, true) ;

        HashedArrayList<PSM> keep = new HashedArrayList<PSM>();
        for (PeptidePair pp : result.getPeptidePairFDR().filteredResults()) {
            keep.addAll(pp.getAllPSMs());
        }

        result.getPsmFDR().retainAll(keep);
    }

    public void setSettings(FDRSettings settings) {
        this.settings = new FDRSettingsImpl(settings);
    }

    public FDRResult calculateFDR(FDRSettings settings, boolean setElementFDR) {
        FDRResult result = new FDRResult();
        this.settings = settings;
        boolean ignoreGroups = this.ignoreGroupsSetting;
        result.setReportFactor(settings.getReportFactor());
        //reset();
        result.setExcludedGroups(new ArrayList<>());

        Logger.getLogger(this.getClass().getName()).log(Level.INFO, "Input PSM :" + getAllPSMs().size() + "\n calculation psm-fdr");
        calculatePSMFDR(setElementFDR, ignoreGroups, result, settings);

        Logger.getLogger(this.getClass().getName()).log(Level.INFO, "fdr PSM :" + result.getPsmFDR().getResultCount() + "\n calculation peptidepair-fdr");
        calculatePeptidePairFDR(setElementFDR, result, settings, ignoreGroups);

        Logger.getLogger(this.getClass().getName()).log(Level.INFO, "fdr peptide-pairs :" + result.getPeptidePairFDR().getResultCount() + "\n calculation protein-group-fdr");
        calculateProteinGroupFDR(ignoreGroups, setElementFDR, settings, result);

        Logger.getLogger(this.getClass().getName()).log(Level.INFO, "fdr protein groups :" + result.getProteinGroupFDR().getResultCount() + "\n filtering peptide pairs by protein groups");
        filterFDRPeptidePairsByFDRProteinGroups(result);

        Logger.getLogger(this.getClass().getName()).log(Level.INFO, "fdr peptide-pairs :" + result.getPeptidePairFDR().getResultCount() + "\n calculation link-fdr");
        calculateLinkFDR(ignoreGroups, setElementFDR, settings, result);

        Logger.getLogger(this.getClass().getName()).log(Level.INFO, "fdr links :" + result.getProteinGroupLinkFDR().getResultCount() + "\n calculation protein-group-pair-fdr");
        calculateProteinGroupPairFDR(ignoreGroups, setElementFDR, settings, result);

        Logger.getLogger(this.getClass().getName()).log(Level.INFO, "fdr protein-group-pairs :" + result.getProteinGroupPairFDR().getResultCount() + "\n filtering links by protein-group-pairs");
        filterFDRLinksByFDRProteinGroupPairs(result);

        Logger.getLogger(this.getClass().getName()).log(Level.INFO, "fdr links :" + result.getProteinGroupLinkFDR().getResultCount() + "\n filtering peptide pairs by links");
        filterFDRPeptidePairsByFDRProteinGroupLinks(result);

        Logger.getLogger(this.getClass().getName()).log(Level.INFO, "fdr peptide-pairs :" + result.getPeptidePairFDR().getResultCount() + "\n filtering psm by peptide pairs");
        filterFDRPSMByFDRPeptidePairs(result);

        Logger.getLogger(this.getClass().getName()).log(Level.INFO, "fdr psms :" + result.getPsmFDR().getResultCount() + "\n filtering ProteinGroups by peptide pairs");
        filterFDRProteinGroupsByFDRPeptidePairs(result);
        Logger.getLogger(this.getClass().getName()).log(Level.INFO, "fdr protein groups :" + result.getProteinGroupFDR().getResultCount());

        if (!result.getExcludedGroups().isEmpty()) {
            if (settings.ignoreValidityChecks()) {
                Logger.getLogger(this.getClass().getName()).log(Level.WARNING, "For some subgroups the FDR calculation is likely unreliable:\n" + MyArrayUtils.toString(result.getExcludedGroups(), ";\n"));
            } else {
                Logger.getLogger(this.getClass().getName()).log(Level.WARNING, "Some FDR groups where ignored as being unreliable:\n" + MyArrayUtils.toString(result.getExcludedGroups(), ";\n"));
            }
        }

        return result;

    }

    public String summaryString(FDRResult result) {
        StringBuffer sb = new StringBuffer();
        sb.append("Input PSMs:");
        sb.append(getAllPSMs().size());
        sb.append(";  FDR PSM:");
        sb.append(result.getPsmFDR().getResultCount());
        sb.append(";  FDR PeptidePairs:");
        sb.append(result.getPeptidePairFDR().getResultCount());
        sb.append(";  FDR ProteinGroups:");
        sb.append(result.getProteinGroupFDR().getResultCount());
        sb.append(";  FDR Links:");
        sb.append(result.getProteinGroupLinkFDR().getResultCount());
        sb.append(";  FDR PPIs:");
        sb.append(result.getProteinGroupPairFDR().getResultCount());
        return sb.toString();
    }

    public Collection<PSM> getInputPSMs() {
        return getAllPSMs();
    }

    public void writeFiles(String path, String baseName, String seperator, FDRResult result, boolean writeAll) throws FileNotFoundException {
        if (seperator.equals(",") || seperator.equals(";")) {
            writeFiles(path, baseName, ".csv", seperator, result, writeAll);
        } else {
            writeFiles(path, baseName, ".tsv", seperator, result, writeAll);
        }
    }

    public void writeFiles(String path, String baseName, String fileextension, String seperator, FDRResult result, boolean writeAll) throws FileNotFoundException {
        CSVRandomAccess csvFormater = new CSVRandomAccess(seperator.charAt(0), '"');
        csvFormater.setLocale(outputlocale);
        File folder = new File(path);
        int n = 0;
        if (!folder.exists()) {
            folder.mkdirs();
        } else if (!folder.isDirectory()) {
            while (folder.exists() && folder.isDirectory()) {
                folder = new File(path + "_" + (++n));
            }
            path = folder.getAbsolutePath();
        }

        String extension = "_xiFDR" + getXiFDRVersion() + fileextension;

        CountOccurence<String> fdrPSMGroupCounts = new CountOccurence<String>();

        String outNameNAPS = path + "/" + baseName + "_NAPs_PSM" + extension;
        PrintWriter psmNAPSOut = null;
        String outNameLinear = path + "/" + baseName + "_Linear_PSM" + extension;
        PrintWriter psmLinearOut = null;
        String outName = path + "/" + baseName + "_INPUT" + extension;
        PrintWriter psmOut = null;
        PrintWriter xiviewOut = null;
        
        if (writeAll) {
            
            Logger.getLogger(this.getClass().getName()).log(Level.INFO, "Write input to " + outName);
            try {
                psmOut = new PrintWriter(outName, csvcharset.name());
            } catch (UnsupportedEncodingException ex) {
                Logger.getLogger(this.getClass().getName()).log(Level.SEVERE, "Encoding error ", ex);
                return;
            }
                
            String header = csvFormater.valuesToString(getPSMHeader()) + seperator + "passed";
            psmOut.println(header);
            for (PSM psm : this.allPSMs) {
                
                psmOut.print(csvFormater.valuesToString(getPSMOutputLine(psm)));
                if (result.getPsmFDR().filteredContains(psm))
                     psmOut.println(seperator + "+");
                else
                     psmOut.println(seperator);
            }
            psmOut.close();
            psmOut = null;
        }
        
        outName = path + "/" + baseName + "_CSM" + extension;
        String xiviewName = path + "/" + baseName + "_xiVIEW" + extension;
        
        if (!csvSummaryOnly) {
            Logger.getLogger(this.getClass().getName()).log(Level.INFO, "Write CSM-results to " + outName);
            String header = csvFormater.valuesToString(getPSMHeader());
            try {
                xiviewOut = new PrintWriter(xiviewName, csvcharset.name());
                xiviewOut.println(csvFormater.valuesToString(getXiViewHeader()));
                psmOut = new PrintWriter(outName, csvcharset.name());
                psmOut.println(header);
                psmLinearOut = new PrintWriter(outNameLinear, csvcharset.name());
                psmLinearOut.println(header);
                psmNAPSOut = new PrintWriter(outNameNAPS, csvcharset.name());
            } catch (UnsupportedEncodingException ex) {
                Logger.getLogger(this.getClass().getName()).log(Level.SEVERE, "Encoding error ", ex);
                return;
            }
            psmNAPSOut.println(header);
        } else {
            psmOut = NullOutputStream.NULLPRINTWRITER;
            psmLinearOut = NullOutputStream.NULLPRINTWRITER;
            psmNAPSOut = NullOutputStream.NULLPRINTWRITER;
            xiviewOut = NullOutputStream.NULLPRINTWRITER;
        }

        ArrayList<PSM> psms = new ArrayList<PSM>(result.getPsmFDR().getResultCount());
        for (SubGroupFdrInfo g : result.getPsmFDR().getGroups()) {
            psms.addAll(g.filteredResult);
        }

        java.util.Collections.sort(psms, new Comparator<PSM>() {

            public int compare(PSM o1, PSM o2) {
                return Double.compare(o2.getScore(), o1.getScore());
            }
        });
//        if (!isPSMScoreHighBetter())
//            java.util.Collections.reverse(fdrPSM);
        int psmCount = 0;
        int psmNonCovTT = 0;
        int psmNonCovTD = 0;
        int psmNonCovDD = 0;
        int psmInternalTT = 0;
        int psmInternalTD = 0;
        int psmInternalDD = 0;
        int psmBetweenTT = 0;
        int psmBetweenTD = 0;
        int psmBetweenDD = 0;

        int psmLinearT = 0;
        int psmLinearD = 0;

        for (PSM pp : psms) {
            fdrPSMGroupCounts.add(pp.getFDRGroup());
            
            if (!csvSummaryOnly) {
                String line = csvFormater.valuesToString(getPSMOutputLine(pp));

                if (pp.isLinear()) {
                    psmLinearOut.println(line);
                } else if (pp.isNonCovalent()) {
                    psmNAPSOut.println(line);
                } else {
                    String xiViewline = csvFormater.valuesToString(getXiViewOutputLine(pp));
                    xiviewOut.println(xiViewline);
                    psmOut.println(line);
                }
            }

            if (pp.isLinear()) {
                if (pp.isTT()) {
                    psmLinearT++;
                } else if (pp.isTD()) {
                    psmLinearD++;
                }
            } else if (pp.isNonCovalent()) {
                if (pp.isTT()) {
                    psmNonCovTT++;
                } else if (pp.isTD()) {
                    psmNonCovTD++;
                } else {
                    psmNonCovDD++;
                }
            } else if (pp.isInternal()) {
                if (pp.isTT()) {
                    psmInternalTT++;
                } else if (pp.isTD()) {
                    psmInternalTD++;
                } else {
                    psmInternalDD++;
                }
            } else {
                if (pp.isTT()) {
                    psmBetweenTT++;
                } else if (pp.isTD()) {
                    psmBetweenTD++;
                } else {
                    psmBetweenDD++;
                }
            }
            psmCount++;
        }
        if (!csvSummaryOnly) {
            psmOut.flush();
            psmOut.close();
            psmLinearOut.flush();
            psmLinearOut.close();
            psmNAPSOut.flush();
            psmNAPSOut.close();
            xiviewOut.flush();
            xiviewOut.close();
            // if we had no linears we just delete the linear file again
            if (psmLinearT+psmLinearD == 0) {
                new File(outNameLinear).delete();
            }
            // same for NAPS
            if (psmNonCovTT+psmNonCovTD+psmNonCovDD == 0) {
                new File(outNameNAPS).delete();
            }
        }

        ArrayList<PeptidePair> peps = new ArrayList<PeptidePair>(result.getPeptidePairFDR().getResultCount());
        for (SubGroupFdrInfo g : result.getPeptidePairFDR().getGroups()) {
            peps.addAll(g.filteredResult);
        }

        java.util.Collections.sort(peps, new Comparator<PeptidePair>() {

            public int compare(PeptidePair o1, PeptidePair o2) {
                return Double.compare(o2.getScore(), o1.getScore());
            }
        });

        CountOccurence<String> fdrPepPairGroupCounts = new CountOccurence<String>();

        int pepInternalTT = 0;
        int pepInternalTD = 0;
        int pepInternalDD = 0;
        int pepNonCovTT = 0;
        int pepNonCovTD = 0;
        int pepNonCovDD = 0;
        int pepBetweenTT = 0;
        int pepBetweenTD = 0;
        int pepBetweenDD = 0;
        int pepCount = 0;

        int pepLinearT = 0;
        int pepLinearD = 0;

        PrintWriter pepsOut = null;
        PrintWriter pepsLinearOut = null;
        PrintWriter pepsNonCovOut = null;
        if (!csvSummaryOnly) {
            outName = path + "/" + baseName + "_PeptidePairs" + extension;
            outNameNAPS = path + "/" + baseName + "_NAPs_PeptidePairs" + extension;
            Logger.getLogger(this.getClass().getName()).log(Level.INFO, "Write peptide pairs results to " + outName);
            try {
                pepsOut = new PrintWriter(outName, csvcharset.name());
            } catch (UnsupportedEncodingException ex) {
                Logger.getLogger(this.getClass().getName()).log(Level.SEVERE, "Encoding error ", ex);
                return;
            }
            String xlPepsHeader = csvFormater.valuesToString(getXLPepsHeader());
            pepsOut.println(xlPepsHeader);

            if (psmLinearT+psmLinearD > 0 ) {
                try {
                    pepsLinearOut = new PrintWriter(path + "/" + baseName + "_Linear_Peptides" + extension, csvcharset.name());
                } catch (UnsupportedEncodingException ex) {
                    Logger.getLogger(this.getClass().getName()).log(Level.SEVERE, "Encoding error ", ex);
                    return;
                }

                Logger.getLogger(this.getClass().getName()).log(Level.INFO, "Write linear peptide results to " + pepsLinearOut);
                String linearPepsHeader = csvFormater.valuesToString(getLinearPepsHeader());
                pepsLinearOut.println(linearPepsHeader);
            }
                
            if (psmNonCovTT+psmNonCovTD+psmNonCovDD > 0 ) {
                Logger.getLogger(this.getClass().getName()).log(Level.INFO, "Write non covalent peptide pair results to " + outName);
                try {
                    pepsNonCovOut = new PrintWriter(outNameNAPS, csvcharset.name());
                } catch (UnsupportedEncodingException ex) {
                    Logger.getLogger(this.getClass().getName()).log(Level.SEVERE, "Encoding error ", ex);
                    return;
                }

                pepsNonCovOut.println(xlPepsHeader);
            }
            
        } else {
            pepsOut = NullOutputStream.NULLPRINTWRITER;
            pepsLinearOut = pepsOut;
        }

        for (PeptidePair pp : peps) {
            fdrPepPairGroupCounts.add(pp.getFDRGroup());

            if (pp.isLinear() && !pp.isLoop()) {

                if (!csvSummaryOnly) {
                    String line = csvFormater.valuesToString(getLinearPepeptideOutputLine(pp));
                    pepsLinearOut.println(line);
                }

                if (pp.isTT()) {
                    pepLinearT++;
                } else if (pp.isTD()) {
                    pepLinearD++;
                }
            } else {
                if (!csvSummaryOnly) {
                    String line = csvFormater.valuesToString(getXlPepeptideOutputLine(pp));
                    if (pp.isNonCovalent()) {
                        pepsNonCovOut.println(line);
                    } else {
                        pepsOut.println(line);
                    }
                }
                if (pp.isNonCovalent()) {
                    if (pp.isTT()) {
                        pepNonCovTT++;
                    } else if (pp.isTD()) {
                        pepNonCovTD++;
                    } else {
                        pepNonCovDD++;
                    }
                } else if (pp.isInternal()) {
                    if (pp.isTT()) {
                        pepInternalTT++;
                    } else if (pp.isTD()) {
                        pepInternalTD++;
                    } else {
                        pepInternalDD++;
                    }
                } else {
                    if (pp.isTT()) {
                        pepBetweenTT++;
                    } else if (pp.isTD()) {
                        pepBetweenTD++;
                    } else {
                        pepBetweenDD++;
                    }
                }
            }
            pepCount++;

        }
        if (!csvSummaryOnly) {
            pepsOut.flush();
            pepsOut.close();
            if (pepsLinearOut != null) {
                pepsLinearOut.flush();
                pepsLinearOut.close();
            }
            if (pepsNonCovOut != null) {
                pepsNonCovOut.flush();
                pepsNonCovOut.close();
            }
        }

        CountOccurence<String> fdrLinkGroupCounts = new CountOccurence<String>();
        ArrayList<ProteinGroupLink> links = new ArrayList<ProteinGroupLink>(result.getProteinGroupLinkFDR().getResultCount());
        for (SubGroupFdrInfo g : result.getProteinGroupLinkFDR().getGroups()) {
            links.addAll(g.filteredResult);
        }

        java.util.Collections.sort(links, new Comparator<ProteinGroupLink>() {

            public int compare(ProteinGroupLink o1, ProteinGroupLink o2) {
                return Double.compare(o2.getScore(), o1.getScore());
            }
        });

//        if (!isPSMScoreHighBetter())
//            java.util.Collections.reverse(fdrProtainGroupLinks);
        int linkInternalTT = 0;
        int linkInternalTD = 0;
        int linkInternalDD = 0;
        int linkBetweenTT = 0;
        int linkBetweenTD = 0;
        int linkBetweenDD = 0;
        int linkCount = 0;

        PrintWriter linksOut = null;
        if (!csvSummaryOnly) {
            try{
                linksOut = new PrintWriter(path + "/" + baseName + "_Links" + extension, csvcharset.name());
            } catch (UnsupportedEncodingException ex) {
                Logger.getLogger(this.getClass().getName()).log(Level.SEVERE, "Encoding error ", ex);
                return;
            }

            String header = csvFormater.valuesToString(getLinkOutputHeader());
            linksOut.println(header);
        } else {
            linksOut = NullOutputStream.NULLPRINTWRITER;
        }

        // write out a table of all links
        for (ProteinGroupLink l : links) {
            fdrLinkGroupCounts.add(l.getFDRGroup());
            if (!csvSummaryOnly) {

                String line = csvFormater.valuesToString(getLinkOutputLine(l));

                linksOut.println(line);
            }
            if (l.isInternal) {
                if (l.isTT()) {
                    linkInternalTT++;
                } else if (l.isTD()) {
                    linkInternalTD++;
                } else {
                    linkInternalDD++;
                }
            } else {
                if (l.isTT()) {
                    linkBetweenTT++;
                } else if (l.isTD()) {
                    linkBetweenTD++;
                } else {
                    linkBetweenDD++;
                }
            }
            linkCount++;
        }
        if (!csvSummaryOnly) {
            linksOut.flush();
            linksOut.close();
        }

        CountOccurence<String> fdrPPIGroupCounts = new CountOccurence<String>();
        ArrayList<ProteinGroupPair> ppis = new ArrayList<ProteinGroupPair>(result.getProteinGroupPairFDR().getResultCount());
        for (SubGroupFdrInfo g : result.getProteinGroupPairFDR().getGroups()) {
            ppis.addAll(g.filteredResult);
        }

        java.util.Collections.sort(ppis, new Comparator<ProteinGroupPair>() {

            public int compare(ProteinGroupPair o1, ProteinGroupPair o2) {
                return Double.compare(o2.getScore(), o1.getScore());
            }
        });

//        if (!isPSMScoreHighBetter())
//            java.util.Collections.reverse(fdrProtainGroupPair);
        int ppiInternalTT = 0;
        int ppiInternalTD = 0;
        int ppiInternalDD = 0;
        int ppiBetweenTT = 0;
        int ppiBetweenTD = 0;
        int ppiBetweenDD = 0;
        int ppiCount = 0;

        // write out a table of all proteinpairs
        PrintWriter ppiOut = null;
        if (!csvSummaryOnly) {
            try {
                ppiOut = new PrintWriter(path + "/" + baseName + "_ppi" + extension, csvcharset.name());
            } catch (UnsupportedEncodingException ex) {
                Logger.getLogger(this.getClass().getName()).log(Level.SEVERE, "Encoding error ", ex);
                return;
            }

            String header = csvFormater.valuesToString(getPPIOutputHeader());
            ppiOut.println(header);
        } else {
            ppiOut = NullOutputStream.NULLPRINTWRITER;
        }

        for (ProteinGroupPair pgp : ppis) {
            fdrPPIGroupCounts.add(pgp.getFDRGroup());

            if (!csvSummaryOnly) {
                String line = csvFormater.valuesToString(getPPIOutputLine(pgp));
                ppiOut.println(line);
            }

            if (pgp.isInternal()) {
                if (pgp.isTT()) {
                    ppiInternalTT++;
                } else if (pgp.isTD()) {
                    ppiInternalTD++;
                } else {
                    ppiInternalDD++;
                }
            } else {
                if (pgp.isTT()) {
                    ppiBetweenTT++;
                } else if (pgp.isTD()) {
                    ppiBetweenTD++;
                } else {
                    ppiBetweenDD++;
                }
            }
            ppiCount++;
        }
        if (!csvSummaryOnly) {
            ppiOut.flush();
            ppiOut.close();
        }

        CountOccurence<String> fdrProteinGroupCounts = new CountOccurence<String>();

        // In sequential self/between boost mode: report the union of both rounds' protein groups
        // with a BoostRound flag ("Self", "Between", "Self+Between").
        // In normal mode: use the merged result as before.
        boolean dualBoostMode = result.getSelfBoostStatus() != null;
        java.util.LinkedHashMap<ProteinGroup, String> pgBoostRound = null;
        ArrayList<ProteinGroup> pgs;

        if (dualBoostMode) {
            HashSet<ProteinGroup> selfSet = new HashSet<>();
            for (ProteinGroup pg : result.getSelfBoostStatus().result.getProteinGroupFDR().filteredResults()) {
                selfSet.add(pg);
            }
            HashSet<ProteinGroup> betweenSet = new HashSet<>();
            for (ProteinGroup pg : result.getBetweenBoostStatus().result.getProteinGroupFDR().filteredResults()) {
                betweenSet.add(pg);
            }
            pgBoostRound = new java.util.LinkedHashMap<>();
            for (ProteinGroup pg : selfSet) {
                pgBoostRound.put(pg, betweenSet.contains(pg) ? "Self+Between" : "Self");
            }
            for (ProteinGroup pg : betweenSet) {
                if (!selfSet.contains(pg)) {
                    pgBoostRound.put(pg, "Between");
                }
            }
            pgs = new ArrayList<>(pgBoostRound.keySet());
        } else {
            pgs = new ArrayList<ProteinGroup>(result.getProteinGroupFDR().getResultCount());
            for (SubGroupFdrInfo g : result.getProteinGroupFDR().getGroups()) {
                pgs.addAll(g.filteredResult);
            }
        }

        java.util.Collections.sort(pgs, new Comparator<ProteinGroup>() {

            @Override
            public int compare(ProteinGroup o1, ProteinGroup o2) {
                return Double.compare(o2.getScore(), o1.getScore());
            }
        });

        int proteinGroupT = 0;
        int proteinGroupD = 0;
        int proteinCount = 0;

        // write out a table of all proteinpairs
        PrintWriter pgOut = null;
        if (!csvSummaryOnly) {
            try{
                pgOut = new PrintWriter(path + "/" + baseName + "_proteingroups" + extension, csvcharset.name());
            } catch (UnsupportedEncodingException ex) {
                Logger.getLogger(this.getClass().getName()).log(Level.SEVERE, "Encoding error ", ex);
                return;
            }

            pgOut.println(csvFormater.valuesToString(getProteinGroupOutputHeader(dualBoostMode)));
        } else {
            pgOut = NullOutputStream.NULLPRINTWRITER;
        }

        for (ProteinGroup pg : pgs) {
            fdrProteinGroupCounts.add(pg.getFDRGroup());
            if (!csvSummaryOnly) {
                if (dualBoostMode) {
                    pgOut.println(csvFormater.valuesToString(getProteinGroupOutput(pg, pgBoostRound.get(pg))));
                } else {
                    pgOut.println(csvFormater.valuesToString(getProteinGroupOutput(pg)));
                }
            }
            if (pg.isDecoy()) {
                proteinGroupD++;
            } else {
                proteinGroupT++;
            }
            proteinCount++;

        }
        if (!csvSummaryOnly) {
            pgOut.flush();
            pgOut.close();
        }

//        if (!isPSMScoreHighBetter())
//            java.util.Collections.reverse(fdrProteinGroups);
        // write out a table of all proteinpairs
        PrintWriter summaryOut = null;
        if (singleSummary) {
            if (singleSummaryOut == null) {
                try {
                    singleSummaryOut = new PrintWriter(path + "/" + baseName + "_summary" + extension, csvcharset.name());
                } catch (UnsupportedEncodingException ex) {
                    Logger.getLogger(this.getClass().getName()).log(Level.SEVERE, "Encoding error ", ex);
                    return;
                }

            }

            summaryOut = singleSummaryOut;
            summaryOut.println("SummaryFile:" + baseName + "_summary" + extension);
        } else {
            try {
                summaryOut = new PrintWriter(path + "/" + baseName + "_summary" + extension, csvcharset.name());
            } catch (UnsupportedEncodingException ex) {
                Logger.getLogger(this.getClass().getName()).log(Level.SEVERE, "Encoding error ", ex);
                return;
            }

        }

        summaryOut.println("------------------------------------------------");
        summaryOut.println("xiFDR Version:" + seperator + OfflineFDR.xiFDRVersion);
        summaryOut.println("Source:" + seperator + csvFormater.quoteValue(getSource()));
        summaryOut.println("----------------FDR Filter----------------------");
        writeOutBasicFDRSettings(summaryOut, seperator, result, false);
        summaryOut.println("\n\n---------------- Filter applied prior FDR----------------------");
        //summaryOut.println("\n\"max next level fdr factor (report-factor):\"" + seperator + result.reportFactor);
        summaryOut.println("\"minimum peptide length\"" + seperator + "" + (m_minPepLength <= 1 ? "unlimited" : m_minPepLength));
        if (result.isUniquePSMs()) {
            summaryOut.println("\"unique PSMs\",, \"(only best scoring CSM/PSM for each peptide + link + charge + modification combination is kept for FDR calculation)\"");
        } else {
            summaryOut.println();
        }

        summaryOut.println("\"minimum peptide coverage >=\"" + seperator + settings.getMinPeptideCoverageFilter());
        summaryOut.println("\"delta/score >=\"" + seperator + settings.getMinDeltaScoreFilter());
        summaryOut.println("\"minimum fragments per peptide >=\"" + seperator + settings.getMinPeptideFragmentsFilter());
        
        if (settings.getMinPeptideStubFilter() > 0) {
            summaryOut.println("\"minimum peptide stubs >=\"" + seperator + settings.getMinPeptideStubFilter() + ",\"(peptides seen with at least one crosslinker stub)\"");
        } else {
            summaryOut.println();
        }
        if (settings.getMinPeptideDoubletFilter()> 0) {
            summaryOut.println("\"minimum peptide stubs >=\"" + seperator + settings.getMinPeptideDoubletFilter() + ",\"(peptides seen with at least one pair of crosslinker stub)\"");
        } else {
            summaryOut.println();
        }
        summaryOut.println("\"ignore potentially consecutive peptides:\"," + seperator + settings.filterConsecutivePeptides());

        summaryOut.println("\n\"Accepted ambiguity:\"");
        summaryOut.println("\"Links for one peptide pair\"" + seperator + "" + (settings.getMaxLinkAmbiguity() == 0 ? "unlimited" : settings.getMaxLinkAmbiguity()));
        summaryOut.println("\"Protein pairs for one peptide pair\"" + seperator + "" + (settings.getMaxProteinAmbiguity() == 0 ? "unlimited" : settings.getMaxProteinAmbiguity()));
        summaryOut.println();
        summaryOut.println("----------------FDR Filter----------------------");
        writeOutBasicFDRSettings(summaryOut, seperator, result, true);
        summaryOut.println("----------------Summary of final FDR result ----------------------");
//        summaryOut.println("Input PSMs" +seperator + "fdr PSM" +seperator + "fdr peptide pairs" +seperator + "fdr links" +seperator + "fdr ppi");
        summaryOut.println("\"class\"" + seperator + "\"all\"" + seperator + "\"Self TT\""
                + seperator + "\"Self TD\"" + seperator + "\"Self DD\""
                + seperator + "\"Between TT\"" + seperator + "\"Between TD\"" + seperator + "\"Between DD\""
                + seperator + "\"Non-Covalent TT\"" + seperator + "\"Non-Covalent TD\"" + seperator + "\"Non-Covalent DD\""
                + seperator + "\"Linear T\"" + seperator + "\"Linear D\"");

        summaryOut.println("\"Input PSMs\"" + seperator + "" + getAllPSMs().size());

        summaryOut.println("\"fdr CSMs\"" + seperator + psmCount + seperator + psmInternalTT + seperator + psmInternalTD + seperator + psmInternalDD
                + seperator + psmBetweenTT + seperator + psmBetweenTD + seperator + psmBetweenDD
                + seperator + psmNonCovTT + seperator + psmNonCovTD + seperator + psmNonCovDD
                + seperator + psmLinearT + seperator + psmLinearD);

        summaryOut.println("\"fdr Peptide Pairs\"" + seperator + pepCount + seperator + pepInternalTT + seperator + pepInternalTD + seperator + pepInternalDD
                + seperator + pepBetweenTT + seperator + pepBetweenTD + seperator + pepBetweenDD
                + seperator + pepNonCovTT + seperator + pepNonCovTD + seperator + pepNonCovDD
                + seperator + pepLinearT + seperator + pepLinearD);

        summaryOut.println("\"fdr Link\"" + seperator + linkCount + seperator + linkInternalTT + seperator + linkInternalTD + seperator + linkInternalDD
                + seperator + linkBetweenTT + seperator + linkBetweenTD + seperator + linkBetweenDD);

        summaryOut.println("\"fdr Protein Group Pairs\"" + seperator + ppiCount + seperator + ppiInternalTT + seperator + ppiInternalTD + seperator + ppiInternalDD
                + seperator + ppiBetweenTT + seperator + ppiBetweenTD + seperator + ppiBetweenDD);

        summaryOut.println("\"fdr Protein Groups\"" + seperator + proteinCount + seperator + seperator + seperator
                + seperator + seperator + seperator
                + seperator + seperator + seperator
                + seperator + proteinGroupT + seperator + proteinGroupD);

        summaryOut.println();
        summaryOut.println();
        summaryOut.println();
        summaryOut.println("---------------- FDR process settings----------------------");
        if (ignoreGroupsSetting) {
            summaryOut.println("\"Groups Where Ignored \"");
        } else {
            summaryOut.println("\"Length-Group:\"" + seperator + "\"" + RArrayUtils.toString(PeptidePair.getLenghtGroup(), seperator) + "\"");
        }
        summaryOut.println();
        if (settings.doOptimize() != null) {
            summaryOut.println("\"Boost\"" + seperator + "\"" + settings.doOptimize().m_shortname + "\"," );
            summaryOut.println("\"Primary objective\"" + seperator + (result.getSelfBoostStatus() != null ? "\"sequential self+between\"" : settings.getBoostMode() == FDRSettings.BoostMode.BETWEEN ? "\"between\"" : "\"total number\""));
            summaryOut.println("\"Boost steps\":" + seperator + "" + settings.getBoostingSteps());
            summaryOut.println("\"Boost Include\"" + seperator + "\""
                    + (settings.boostDeltaScore() ? "delta score;" : "")
                    + (settings.boostMinFragments() ? "Min Fragments;" : "")
                    + (settings.boostPepCoverage() ? "min Coverage;" : "")
                    + (settings.boostPSMs() ? "PSMs;" : "")
                    + (settings.boostPeptidePairs() ? "Peptide Pairs;" : "")
                    + (settings.boostProteins() ? "Protein Groups;" : "")
                    + (settings.boostLinks() ? "Residue Pairs;" : "")
                    + "\""
            );
            if (settings.twoStepOptimization()) {
                summaryOut.println("\"Boost prefilter independent of FDR filter\"");
            } else {
                summaryOut.println("\"Boost prefilter and FDR filter together\"");
            }
            if (result.getSelfBoostStatus() != null) {
                summaryOut.println();
                summaryOut.println("\"--- Sequential boost: Round 1 (Self) converged settings ---\"");
                writeBoostRoundSettings(summaryOut, seperator, result.getSelfBoostStatus());
                summaryOut.println("\"--- Sequential boost: Round 2 (Between) converged settings ---\"");
                writeBoostRoundSettings(summaryOut, seperator, result.getBetweenBoostStatus());
            }
        }
        summaryOut.println();




        summaryOut.println("\n\n\n\"----------------Detailed summary for each FDR level----------------------\"");
        summaryOut.println("\"Per level for each group following information are provided:\"");
        summaryOut.println("Input, \"Number of matches that where considered as input (e.g. the total PSM or the number peptide pairs that passed the PSM-level FDR)\"");
        summaryOut.println("Input TT, \"Number of target target matches (or just target in case of linear matches)\"");
        summaryOut.println("Input TD, \"Number of target decoy matches - independent of order (or just decoy in case of linear matches)\"");
        summaryOut.println("Input DD, \"Number of decoy decoy matches\"");
        summaryOut.println("passing FDR, \"Number of matches passing the FDR (on this level - final number can be smaller do to higher level filter)\"");
        summaryOut.println("\"FDR TT\", \"Number of target target matches passing the level FDR - disregarding higher level FDR filter\"");
        summaryOut.println("\"FDR TD\", \"Number of target decoy matches passing the level FDR - disregarding higher level FDR filter\"");
        summaryOut.println("\"FDR DD\", \"Number of decoy decoy matches passing the level FDR - disregarding higher level FDR filter\"");
        summaryOut.println("\"lower FDR\", \"The next FDR < target FDR, that could be calculated (to give an idea of the precision of the FDR calculation)\"");
        summaryOut.println("\"higher FDR\", \"The next FDR > targetFDR, that could be calculated (to give an idea of the precision of the FDR calculation)\"");
        summaryOut.println("\"final\", \"The number of matches passing this *AND* the higher level FDR filter\"");

        summaryOut.println("\n\"--------------------------------------\"");
//        summaryOut.println("\n\"linear fdr psm\"" + seperator + "" + (psmLinearT + psmLinearD) + "\n\"linear fdr peptide pairs\"" + seperator + "" + (pepLinearT + pepLinearD) + "\n\nfdr protein groups" + seperator + "" + fdrProteinGroups.size());
        String header = "Petide Spectrum Matches detailed summary";
//        HashMap<Integer,String> groups = new HashMap<Integer,String>();
//        for (String k : result.psmFDR.getGroupIDs()) {
//            groups.put(k,PSM.getFDRGroupName(k));
//        }
        FDRResultLevel level = result.getPsmFDR();
        levelSummary(summaryOut, header, level, seperator);

        summaryOut.println("\"--------------------------------------\"");
        header = "Petide Pairs detailed summary";
//        groups.clear();
//        for (Integer k : result.peptidePairFDR.getGroupIDs()) {
//            groups.put(k,PeptidePair.getFDRGroupName(k));
//        }
        level = result.getPeptidePairFDR();
        levelSummary(summaryOut, header, level, seperator);

        summaryOut.println("\"--------------------------------------\"");
        header = "Protein groups detailed summary";
//        groups.clear();
//        for (Integer k : result.proteinGroupFDR.getGroupIDs()) {
//            groups.put(k,ProteinGroup.getFDRGroupName(k));
//        }
        level = result.getProteinGroupFDR();
        levelSummary(summaryOut, header, level, seperator);

        summaryOut.println("\"--------------------------------------\"");
        header = "Protein group links detailed summary";
        level = result.getProteinGroupLinkFDR();
        levelSummary(summaryOut, header, level, seperator);

        summaryOut.println("\"--------------------------------------\"");
        header = "Protein group pairs detailed summary";

        level = result.getProteinGroupPairFDR();
        levelSummary(summaryOut, header, level, seperator);

        summaryOut.flush();
        if (!singleSummary) {
            summaryOut.close();
        }

    }

    public String getSummary(FDRResult result) {
        int n = 0;

        CountOccurence<String> fdrPSMGroupCounts = new CountOccurence<String>();

        ArrayList<PSM> psms = new ArrayList<PSM>(result.getPsmFDR().getResultCount());
        for (SubGroupFdrInfo g : result.getPsmFDR().getGroups()) {
            psms.addAll(g.filteredResult);
        }

        int psmCount = 0;
        int psmNonCovTT = 0;
        int psmNonCovTD = 0;
        int psmNonCovDD = 0;
        int psmInternalTT = 0;
        int psmInternalTD = 0;
        int psmInternalDD = 0;
        int psmBetweenTT = 0;
        int psmBetweenTD = 0;
        int psmBetweenDD = 0;

        int psmLinearT = 0;
        int psmLinearD = 0;

        for (SubGroupFdrInfo<PSM> g : result.getPsmFDR().getGroups()) {
            for (PSM pp : g.filteredResult) {
                fdrPSMGroupCounts.add(pp.getFDRGroup());
                if (pp.isLinear()) {
                    if (pp.isTT()) {
                        psmLinearT++;
                    } else if (pp.isTD()) {
                        psmLinearD++;
                    }
                } else if (pp.isNonCovalent()) {
                    if (pp.isTT()) {
                        psmNonCovTT++;
                    } else if (pp.isTD()) {
                        psmNonCovTD++;
                    } else {
                        psmNonCovDD++;
                    }
                } else if (pp.isInternal()) {
                    if (pp.isTT()) {
                        psmInternalTT++;
                    } else if (pp.isTD()) {
                        psmInternalTD++;
                    } else {
                        psmInternalDD++;
                    }
                } else {
                    if (pp.isTT()) {
                        psmBetweenTT++;
                    } else if (pp.isTD()) {
                        psmBetweenTD++;
                    } else {
                        psmBetweenDD++;
                    }
                }
                psmCount++;
            }
        }

        ArrayList<PeptidePair> peps = new ArrayList<PeptidePair>(result.getPeptidePairFDR().getResultCount());
        for (SubGroupFdrInfo g : result.getPeptidePairFDR().getGroups()) {
            peps.addAll(g.filteredResult);
        }

        CountOccurence<String> fdrPepPairGroupCounts = new CountOccurence<String>();

        int pepInternalTT = 0;
        int pepInternalTD = 0;
        int pepInternalDD = 0;
        int pepNonCovTT = 0;
        int pepNonCovTD = 0;
        int pepNonCovDD = 0;
        int pepBetweenTT = 0;
        int pepBetweenTD = 0;
        int pepBetweenDD = 0;
        int pepCount = 0;

        int pepLinearT = 0;
        int pepLinearD = 0;

        for (PeptidePair pp : peps) {
            fdrPepPairGroupCounts.add(pp.getFDRGroup());

            if (pp.isLinear() && !pp.isLoop()) {

                if (pp.isTT()) {
                    pepLinearT++;
                } else if (pp.isTD()) {
                    pepLinearD++;
                }
            } else {
                if (pp.isNonCovalent()) {
                    if (pp.isTT()) {
                        pepNonCovTT++;
                    } else if (pp.isTD()) {
                        pepNonCovTD++;
                    } else {
                        pepNonCovDD++;
                    }
                } else if (pp.isInternal()) {
                    if (pp.isTT()) {
                        pepInternalTT++;
                    } else if (pp.isTD()) {
                        pepInternalTD++;
                    } else {
                        pepInternalDD++;
                    }
                } else {
                    if (pp.isTT()) {
                        pepBetweenTT++;
                    } else if (pp.isTD()) {
                        pepBetweenTD++;
                    } else {
                        pepBetweenDD++;
                    }
                }
            }
            pepCount++;

        }

        CountOccurence<String> fdrLinkGroupCounts = new CountOccurence<String>();
        ArrayList<ProteinGroupLink> links = new ArrayList<ProteinGroupLink>(result.getProteinGroupLinkFDR().getResultCount());
        for (SubGroupFdrInfo g : result.getProteinGroupLinkFDR().getGroups()) {
            links.addAll(g.filteredResult);
        }

//        if (!isPSMScoreHighBetter())
//            java.util.Collections.reverse(fdrProtainGroupLinks);
        int linkInternalTT = 0;
        int linkInternalTD = 0;
        int linkInternalDD = 0;
        int linkBetweenTT = 0;
        int linkBetweenTD = 0;
        int linkBetweenDD = 0;
        int linkCount = 0;


        // write out a table of all links
        for (ProteinGroupLink l : links) {
            fdrLinkGroupCounts.add(l.getFDRGroup());
            if (l.isInternal) {
                if (l.isTT()) {
                    linkInternalTT++;
                } else if (l.isTD()) {
                    linkInternalTD++;
                } else {
                    linkInternalDD++;
                }
            } else {
                if (l.isTT()) {
                    linkBetweenTT++;
                } else if (l.isTD()) {
                    linkBetweenTD++;
                } else {
                    linkBetweenDD++;
                }
            }
            linkCount++;
        }

        CountOccurence<String> fdrPPIGroupCounts = new CountOccurence<String>();
        ArrayList<ProteinGroupPair> ppis = new ArrayList<ProteinGroupPair>(result.getProteinGroupPairFDR().getResultCount());
        for (SubGroupFdrInfo g : result.getProteinGroupPairFDR().getGroups()) {
            ppis.addAll(g.filteredResult);
        }

        int ppiInternalTT = 0;
        int ppiInternalTD = 0;
        int ppiInternalDD = 0;
        int ppiBetweenTT = 0;
        int ppiBetweenTD = 0;
        int ppiBetweenDD = 0;
        int ppiCount = 0;


        for (ProteinGroupPair pgp : ppis) {
            fdrPPIGroupCounts.add(pgp.getFDRGroup());

            if (pgp.isInternal()) {
                if (pgp.isTT()) {
                    ppiInternalTT++;
                } else if (pgp.isTD()) {
                    ppiInternalTD++;
                } else {
                    ppiInternalDD++;
                }
            } else {
                if (pgp.isTT()) {
                    ppiBetweenTT++;
                } else if (pgp.isTD()) {
                    ppiBetweenTD++;
                } else {
                    ppiBetweenDD++;
                }
            }
            ppiCount++;
        }

        CountOccurence<String> fdrProteinGroupCounts = new CountOccurence<String>();
        ArrayList<ProteinGroup> pgs = new ArrayList<ProteinGroup>(result.getProteinGroupFDR().getResultCount());
        for (SubGroupFdrInfo g : result.getProteinGroupFDR().getGroups()) {
            pgs.addAll(g.filteredResult);
        }

        int proteinGroupT = 0;
        int proteinGroupD = 0;
        int proteinCount = 0;


        for (ProteinGroup pg : pgs) {
            fdrProteinGroupCounts.add(pg.getFDRGroup());
            if (pg.isDecoy()) {
                proteinGroupD++;
            } else {
                proteinGroupT++;
            }
            proteinCount++;

        }
        
        String seperator="\t";
        CSVRandomAccess csvFormater = new CSVRandomAccess('\t', '"');
        csvFormater.setLocale(outputlocale);

        StringWriter so = new StringWriter();
        PrintWriter summaryOut = new PrintWriter(so);
        summaryOut.println("------------------------------------------------");
        summaryOut.println("xiFDR Version:" + seperator + OfflineFDR.xiFDRVersion);
        summaryOut.println("Source:" + seperator + csvFormater.quoteValue(getSource()));
        summaryOut.println("----------------FDR Filter----------------------");
        writeOutBasicFDRSettings(summaryOut, seperator, result, false);
        summaryOut.println("\n\n---------------- Filter applied prior FDR----------------------");
        //summaryOut.println("\n\"max next level fdr factor (report-factor):\"" + seperator + result.reportFactor);
        summaryOut.println("\"minimum peptide length\"" + seperator + "" + (m_minPepLength <= 1 ? "unlimited" : m_minPepLength));
        if (result.isUniquePSMs()) {
            summaryOut.println("\"unique PSMs\",, \"(only best scoring CSM/PSM for each peptide + link + charge + modification combination is kept for FDR calculation)\"");
        } else {
            summaryOut.println();
        }

        summaryOut.println("\"minimum peptide coverage >=\"" + seperator + settings.getMinPeptideCoverageFilter());
        summaryOut.println("\"delta/score >=\"" + seperator + settings.getMinDeltaScoreFilter());
        summaryOut.println("\"minimum fragments per peptide >=\"" + seperator + settings.getMinPeptideFragmentsFilter());
        
        if (settings.getMinPeptideStubFilter() > 0) {
            summaryOut.println("\"minimum peptide stubs >=\"" + seperator + settings.getMinPeptideStubFilter() + ",\"(peptides seen with at least one crosslinker stub)\"");
        } else {
            summaryOut.println();
        }
        if (settings.getMinPeptideDoubletFilter()> 0) {
            summaryOut.println("\"minimum peptide stubs >=\"" + seperator + settings.getMinPeptideDoubletFilter() + ",\"(peptides seen with at least one pair of crosslinker stub)\"");
        } else {
            summaryOut.println();
        }
        if (settings.filterConsecutivePeptides()) {
            summaryOut.println("\"ignore potentially consecutive peptides\"");
        } else {
            summaryOut.println();
        }

        summaryOut.println("\n\"Accepted ambiguity:\"");
        summaryOut.println("\"Links for one peptide pair\"" + seperator + "" + (settings.getMaxLinkAmbiguity() == 0 ? "unlimited" : settings.getMaxLinkAmbiguity()));
        summaryOut.println("\"Protein pairs for one peptide pair\"" + seperator + "" + (settings.getMaxProteinAmbiguity() == 0 ? "unlimited" : settings.getMaxProteinAmbiguity()));
        summaryOut.println();
        summaryOut.println("----------------FDR Filter----------------------");
        writeOutBasicFDRSettings(summaryOut, seperator, result, true);
        summaryOut.println("----------------Summary of final FDR result ----------------------");
//        summaryOut.println("Input PSMs" +seperator + "fdr PSM" +seperator + "fdr peptide pairs" +seperator + "fdr links" +seperator + "fdr ppi");
        summaryOut.println("\"class\"" + seperator + "\"all\"" + seperator + "\"Self TT\""
                + seperator + "\"Self TD\"" + seperator + "\"Self DD\""
                + seperator + "\"Between TT\"" + seperator + "\"Between TD\"" + seperator + "\"Between DD\""
                + seperator + "\"Non-Covalent TT\"" + seperator + "\"Non-Covalent TD\"" + seperator + "\"Non-Covalent DD\""
                + seperator + "\"Linear T\"" + seperator + "\"Linear D\"");

        summaryOut.println("\"Input PSMs\"" + seperator + "" + getAllPSMs().size());

        summaryOut.println("\"fdr CSMs\"" + seperator + psmCount + seperator + psmInternalTT + seperator + psmInternalTD + seperator + psmInternalDD
                + seperator + psmBetweenTT + seperator + psmBetweenTD + seperator + psmBetweenDD
                + seperator + psmNonCovTT + seperator + psmNonCovTD + seperator + psmNonCovDD
                + seperator + psmLinearT + seperator + psmLinearD);

        summaryOut.println("\"fdr Peptide Pairs\"" + seperator + pepCount + seperator + pepInternalTT + seperator + pepInternalTD + seperator + pepInternalDD
                + seperator + pepBetweenTT + seperator + pepBetweenTD + seperator + pepBetweenDD
                + seperator + pepNonCovTT + seperator + pepNonCovTD + seperator + pepNonCovDD
                + seperator + pepLinearT + seperator + pepLinearD);

        summaryOut.println("\"fdr Link\"" + seperator + linkCount + seperator + linkInternalTT + seperator + linkInternalTD + seperator + linkInternalDD
                + seperator + linkBetweenTT + seperator + linkBetweenTD + seperator + linkBetweenDD);

        summaryOut.println("\"fdr Protein Group Pairs\"" + seperator + ppiCount + seperator + ppiInternalTT + seperator + ppiInternalTD + seperator + ppiInternalDD
                + seperator + ppiBetweenTT + seperator + ppiBetweenTD + seperator + ppiBetweenDD);

        summaryOut.println("\"fdr Protein Groups\"" + seperator + proteinCount + seperator + seperator + seperator
                + seperator + seperator + seperator
                + seperator + seperator + seperator
                + seperator + proteinGroupT + seperator + proteinGroupD);

        summaryOut.println();
        summaryOut.println();
        summaryOut.println();
        summaryOut.println("---------------- FDR process settings----------------------");
        if (ignoreGroupsSetting) {
            summaryOut.println("\"Groups Where Ignored \"");
        } else {
            summaryOut.println("\"Length-Group:\"" + seperator + "\"" + RArrayUtils.toString(PeptidePair.getLenghtGroup(), seperator) + "\"");
        }
        summaryOut.println();
        if (settings.doOptimize() != null) {
            summaryOut.println("\"Boost\"" + seperator + "\"" + settings.doOptimize().m_shortname + "\"," );
            summaryOut.println("\"Primary objective\"" + seperator + (result.getSelfBoostStatus() != null ? "\"sequential self+between\"" : settings.getBoostMode() == FDRSettings.BoostMode.BETWEEN ? "\"between\"" : "\"total number\""));
            summaryOut.println("\"Boost steps\":" + seperator + "" + settings.getBoostingSteps());
            summaryOut.println("\"Boost Include\"" + seperator + "\""
                    + (settings.boostDeltaScore() ? "delta score;" : "")
                    + (settings.boostMinFragments() ? "Min Fragments;" : "")
                    + (settings.boostPepCoverage() ? "min Coverage;" : "")
                    + (settings.boostPSMs() ? "PSMs;" : "")
                    + (settings.boostPeptidePairs() ? "Peptide Pairs;" : "")
                    + (settings.boostProteins() ? "Protein Groups;" : "")
                    + (settings.boostLinks() ? "Residue Pairs;" : "")
                    + "\""
            );
            if (settings.twoStepOptimization()) {
                summaryOut.println("\"Boost prefilter independent of FDR filter\"");
            } else {
                summaryOut.println("\"Boost prefilter and FDR filter together\"");
            }
            if (result.getSelfBoostStatus() != null) {
                summaryOut.println();
                summaryOut.println("\"--- Sequential boost: Round 1 (Self) converged settings ---\"");
                writeBoostRoundSettings(summaryOut, seperator, result.getSelfBoostStatus());
                summaryOut.println("\"--- Sequential boost: Round 2 (Between) converged settings ---\"");
                writeBoostRoundSettings(summaryOut, seperator, result.getBetweenBoostStatus());
            }
        }
        summaryOut.println();




        summaryOut.println("\n\n\n\"----------------Detailed summary for each FDR level----------------------\"");
        summaryOut.println("\"Per level for each group following information are provided:\"");
        summaryOut.println("Input, \"Number of matches that where considered as input (e.g. the total PSM or the number peptide pairs that passed the PSM-level FDR)\"");
        summaryOut.println("Input TT, \"Number of target target matches (or just target in case of linear matches)\"");
        summaryOut.println("Input TD, \"Number of target decoy matches - independent of order (or just decoy in case of linear matches)\"");
        summaryOut.println("Input DD, \"Number of decoy decoy matches\"");
        summaryOut.println("passing FDR, \"Number of matches passing the FDR (on this level - final number can be smaller do to higher level filter)\"");
        summaryOut.println("\"FDR TT\", \"Number of target target matches passing the level FDR - disregarding higher level FDR filter\"");
        summaryOut.println("\"FDR TD\", \"Number of target decoy matches passing the level FDR - disregarding higher level FDR filter\"");
        summaryOut.println("\"FDR DD\", \"Number of decoy decoy matches passing the level FDR - disregarding higher level FDR filter\"");
        summaryOut.println("\"lower FDR\", \"The next FDR < target FDR, that could be calculated (to give an idea of the precision of the FDR calculation)\"");
        summaryOut.println("\"higher FDR\", \"The next FDR > targetFDR, that could be calculated (to give an idea of the precision of the FDR calculation)\"");
        summaryOut.println("\"final\", \"The number of matches passing this *AND* the higher level FDR filter\"");
        
        summaryOut.println("\n\"--------------------------------------\"");
//        summaryOut.println("\n\"linear fdr psm\"" + seperator + "" + (psmLinearT + psmLinearD) + "\n\"linear fdr peptide pairs\"" + seperator + "" + (pepLinearT + pepLinearD) + "\n\nfdr protein groups" + seperator + "" + fdrProteinGroups.size());
        String header = "Petide Spectrum Matches detailed summary";
//        HashMap<Integer,String> groups = new HashMap<Integer,String>();
//        for (String k : result.psmFDR.getGroupIDs()) {
//            groups.put(k,PSM.getFDRGroupName(k));
//        }
        FDRResultLevel level = result.getPsmFDR();
        levelSummary(summaryOut, header, level, seperator);

        summaryOut.println("\"--------------------------------------\"");
        header = "Petide Pairs detailed summary";
//        groups.clear();
//        for (Integer k : result.peptidePairFDR.getGroupIDs()) {
//            groups.put(k,PeptidePair.getFDRGroupName(k));
//        }
        level = result.getPeptidePairFDR();
        levelSummary(summaryOut, header, level, seperator);

        summaryOut.println("\"--------------------------------------\"");
        header = "Protein groups detailed summary";
//        groups.clear();
//        for (Integer k : result.proteinGroupFDR.getGroupIDs()) {
//            groups.put(k,ProteinGroup.getFDRGroupName(k));
//        }
        level = result.getProteinGroupFDR();
        levelSummary(summaryOut, header, level, seperator);

        summaryOut.println("\"--------------------------------------\"");
        header = "Protein group links detailed summary";
        level = result.getProteinGroupLinkFDR();
        levelSummary(summaryOut, header, level, seperator);

        summaryOut.println("\"--------------------------------------\"");
        header = "Protein group pairs detailed summary";

        level = result.getProteinGroupPairFDR();
        levelSummary(summaryOut, header, level, seperator);
        summaryOut.flush();
        summaryOut.close();
        return so.toString();
    }
    
    
    private void writeBoostRoundSettings(PrintWriter out, String sep, MaximisingStatus s) {
        out.println("\"PSM FDR\"" + sep + s.showPSMFDR);
        out.println("\"Peptide Pair FDR\"" + sep + s.showPepFDR);
        out.println("\"Protein Group FDR\"" + sep + s.showProtFDR);
        out.println("\"Residue Pair FDR\"" + sep + s.showLinkFDR);
        out.println("\"Protein Group Pair FDR\"" + sep + s.showProtPairFDR);
        out.println("\"minimum score >=\"" + sep + s.showMinScore);
        out.println("\"delta/score >=\"" + sep + s.showDelta);
        out.println("\"minimum peptide coverage >=\"" + sep + s.showPepCoverage);
        out.println("\"minimum fragments per peptide >=\"" + sep + s.showMinFrags);
        out.println("\"minimum peptide stubs >=\"" + sep + s.showMinStubs);
        out.println("\"minimum peptide doublets >=\"" + sep + s.showMinDoublets);
    }

    protected void writeOutBasicFDRSettings(PrintWriter summaryOut, String seperator, FDRResult result, boolean minPep) {
        summaryOut.println(",\"Target FDRs:\"" + (minPep ? seperator + "Minimum supporting peptides" :""));
        summaryOut.println("psm" + seperator + " " +
                (result.getPsmFDR().getTargetFDR()>1 ? "unrestricted" : "" + result.getPsmFDR().getTargetFDR()));
        summaryOut.println("\"peptide pair\"" + seperator + " " +
                (result.getPeptidePairFDR().getTargetFDR() > 1 ? "unrestricted" : "" + result.getPeptidePairFDR().getTargetFDR()));
        summaryOut.println("\"protein group\"" + seperator + " " +
                (result.getProteinGroupFDR().getTargetFDR() > 1 ? "unrestricted" : "" + result.getProteinGroupFDR().getTargetFDR()) +
                (minPep ? seperator + getMinPepPerProteinGroup() : ""));
        summaryOut.println("Residue Pair" + seperator + " " +
                (result.getProteinGroupLinkFDR().getTargetFDR() > 1? "unrestricted" : "" + result.getProteinGroupLinkFDR().getTargetFDR()) +
                (minPep ? seperator + getMinPepPerProteinGroupLink() : ""));
        summaryOut.println("\"Protein Group Pair\"" + seperator + " " +
                (result.getProteinGroupPairFDR().getTargetFDR() >1 ? "unrestricted" : "" + result.getProteinGroupPairFDR().getTargetFDR()) +
                (minPep ? seperator + getMinPepPerProteinGroupPair() : ""));
    }

    /**
     * @return the m_maximumLinkAmbiguity
     */
    public int getMaximumLinkAmbiguity() {
        return settings.getMaxLinkAmbiguity();
    }

    /**
     * @param m_maximumLinkAmbiguity the m_maximumLinkAmbiguity to set
     */
    public void setMaximumLinkAmbiguity(int m_maximumLinkAmbiguity) {
        settings.setMaxLinkAmbiguity(m_maximumLinkAmbiguity);
    }

    /**
     *
     */
    public int getMinimumPeptideLength() {
        return m_minPepLength;
    }

    /**
     * @param m_maximumLinkAmbiguity the m_maximumLinkAmbiguity to set
     */
    public void setMinimumPeptideLength(int minimumPeptideLength) {
        this.m_minPepLength = minimumPeptideLength;
    }

    /**
     * @return the m_maximumProteinAmbiguity
     */
    public int getMaximumProteinAmbiguity() {
        return settings.getMaxProteinAmbiguity();
    }

    /**
     * @param m_maximumProteinAmbiguity the m_maximumProteinAmbiguity to set
     */
    public void setMaximumProteinAmbiguity(int m_maximumProteinAmbiguity) {
        this.settings.setMaxProteinAmbiguity(m_maximumProteinAmbiguity);
    }

//    private <T extends FDRSelfAdd<T>> HashedArrayList<T> fdr(double fdr, double safetyfactor, Collection<T> c, HashMap<Integer, Double> nextFDR, HashMap<Integer, Integer> inputCounts, HashMap<Integer, Integer> resultCounts, double tCount, double dCount, int minPepCount, boolean ignoreGroups,boolean setElementFDR) {
//        HashMap<Integer, ArrayList<T>> groupedList = new HashMap<Integer, ArrayList<T>>(4);
//        HashMap<Integer, UpdateableInteger> gTT = new HashMap<Integer, UpdateableInteger>(8);
//        HashMap<Integer, UpdateableInteger> gTD = new HashMap<Integer, UpdateableInteger>(8);
//        HashMap<Integer, UpdateableInteger> gDD = new HashMap<Integer, UpdateableInteger>(8);
//
//        HashedArrayList<T> ret = new HashedArrayList<T>(c.size());
//
//        if (c.isEmpty()) {
//            return ret;
//        }
//
//        if (fdr == 1) {
//            fdr = 1000;
//            safetyfactor = 1000;
//        }
//
//
//        // split the data up into fdr-groups
//        for (T e : c) {
//            if (e.getPeptidePairCount() >= minPepCount) {
//                Integer fdrgroup = e.getFDRGroup();
//                if (ignoreGroups) {
//                    fdrgroup = -1;
//                } else {
//                    fdrgroup = e.getFDRGroup();
//                }
//                UpdateableInteger cTT;
//                UpdateableInteger cTD;
//                UpdateableInteger cDD;
//                ArrayList<T> gl = groupedList.get(fdrgroup);
//                if (gl == null) {
//                    gl = new ArrayList<T>();
//                    groupedList.put(fdrgroup, gl);
//                    if (e.isTT()) {
//                        gTT.put(fdrgroup, new UpdateableInteger(1));
//                        gTD.put(fdrgroup, new UpdateableInteger(0));
//                        gDD.put(fdrgroup, new UpdateableInteger(0));
//                    } else if (e.isTD()) {
//                        gTT.put(fdrgroup, new UpdateableInteger(0));
//                        gTD.put(fdrgroup, new UpdateableInteger(1));
//                        gDD.put(fdrgroup, new UpdateableInteger(0));
//                    } else {
//                        gTT.put(fdrgroup, new UpdateableInteger(0));
//                        gTD.put(fdrgroup, new UpdateableInteger(0));
//                        gDD.put(fdrgroup, new UpdateableInteger(1));
//                    }
//                } else {
//                    if (e.isTT()) {
//                        gTT.get(fdrgroup).value++;
//                    } else if (e.isTD()) {
//                        gTD.get(fdrgroup).value++;
//                    } else {
//                        gDD.get(fdrgroup).value++;
//                    }
//                }
//                gl.add(e);
//            }
//        }
//
//        for (Integer fdrgroup : groupedList.keySet()) {
//            int TT = gTT.get(fdrgroup).value;
//            int TD = gTD.get(fdrgroup).value;
//            int DD = gDD.get(fdrgroup).value;
//            ArrayList<T> group = groupedList.get(fdrgroup);
//            inputCounts.put(fdrgroup, group.size());
//            ArrayList<T> groupResult = new ArrayList<T>();
//            double prevFDR = subFDR(TD, DD, TT, group, fdr, safetyfactor, groupResult, tCount, dCount,setElementFDR);
//            nextFDR.put(fdrgroup, prevFDR);
//            ret.addAll(groupResult);
//            resultCounts.put(fdrgroup, groupResult.size());
//
//        }
//
//
//        if (ret.size() == 0 && c.size() > 100) {
//            // we didn't get any results through. try a non grouped
//            int TT = 0;
//            int TD = 0;
//            int DD = 0;
//            for (Integer fdrgroup : groupedList.keySet()) {
//                TT += gTT.get(fdrgroup).value;
//                TD += gTD.get(fdrgroup).value;
//                DD += gDD.get(fdrgroup).value;
//            }
//            ArrayList<T> all = new ArrayList<T>(c);
//            inputCounts.put(-1, c.size());
//            nextFDR.put(-1, subFDR(TD, DD, TT, all, fdr, safetyfactor, ret, tCount, dCount,setElementFDR));
//            resultCounts.put(-1, ret.size());
//        }
//
//
//        return ret;
//    }
//    private <T> SubGroupFdrInfo<T> joinSubFDRInfos(HashMap<Integer, SubGroupFdrInfo<T>> groupInfos, boolean store) {
//        SubGroupFdrInfo<T> joined = groupInfos.get(-1);
//        if (joined == null) {
//            joined = new SubGroupFdrInfo();
//            joined.results = new HashedArrayList<T>();
//        
//            for (SubGroupFdrInfo sgi : groupInfos.values()) {
//                joined.DD+=sgi.DD;
//                joined.TD+=sgi.TD;
//                joined.TT+=sgi.TT;
//                joined.higherFDR+=sgi.higherFDR;
//                joined.lowerFDR+=sgi.lowerFDR;
//                joined.resultCount+=sgi.resultCount;
//                joined.inputCount+=sgi.inputCount;
//                joined.saftyfactor+=sgi.saftyfactor;
//                joined.targteFDR+=sgi.targteFDR;
//                joined.results.addAll(sgi.results);
//                joined.filteredResult.addAll(sgi.filteredResult);
//            }
//            int groupCount = groupInfos.size();
//            joined.higherFDR/=groupCount;
//            joined.lowerFDR/=groupCount;
//            joined.saftyfactor/=groupCount;
//            joined.targteFDR/=groupCount;
//            if (store)
//                groupInfos.put(-1, joined);
//        }
//        
//        return joined;
//        
//    }
    private <T extends AbstractFDRElement<T>> void defineConnectedness(Collection<T> list) {
        double maxSupport = 0;
        SelfAddHashSet<Site> supports;
        supports = new SelfAddHashSet<Site>();

        // count how often each site was found
        for (T e : list) {
            Site s1 = supports.register(e.getLinkSite1());
            if (s1.getConnectedness() > maxSupport) {
                maxSupport = s1.getConnectedness();
            }
            Site s2 = e.getLinkSite2();
            if (s2 != null) {
                s2 = supports.register(e.getLinkSite2());
                if (s2.getConnectedness() > maxSupport) {
                    maxSupport = s2.getConnectedness();
                }
            }
        }

        // how connected are the second sites of a link
        double maxLinkedSupport = 0;
        SelfAddHashSet<Site> linkedSupports = new SelfAddHashSet<Site>();
        linkedSupports.selfAdd = false;
        for (T e : list) {
            Site s1 = supports.get(e.getLinkSite1());
            Site s2 = supports.get(e.getLinkSite2());
            Site ls1 = e.getLinkSite1();
            ls1.setConnectedness(0);
            ls1 = linkedSupports.register(ls1);
            if (s2 != null) {
                Site ls2 = e.getLinkSite2();
                ls2.setConnectedness(0);
                ls2 = linkedSupports.register(ls2);
                double lsc1 = ls1.getConnectedness() + s2.getConnectedness();
                if (maxLinkedSupport < lsc1) {
                    maxLinkedSupport = lsc1;
                }
                double lsc2 = ls2.getConnectedness() + s1.getConnectedness();
                if (maxLinkedSupport < lsc2) {
                    maxLinkedSupport = lsc2;
                }
                ls1.setConnectedness(lsc1);
                ls1.setConnectedness(lsc2);
            }
        }

        // now we know the conected ness of each link site and how connected the linked link-sites are
        // so we turn that into a metric for each link
        for (T e : list) {
            Site sup1 = supports.get(e.getLinkSite1());
            Site s1 = sup1;
            if (sup1 == null) {
                sup1 = s1;
            }
            double support = 0;
            support = s1.getConnectedness();
            double linkedSupport = linkedSupports.get(s1).getConnectedness();
            Site s2 = e.getLinkSite1();
            if (s2 != null) {
                s2 = supports.get(s2);
                support += s2.getConnectedness();
                linkedSupport += linkedSupports.get(s2).getConnectedness();
            }
            e.setLinkedSupport(support / (maxSupport) + linkedSupport / (2 * maxLinkedSupport));
        }
    }

    /**
     * test whether a result for a subgroup should be considered valid
     *
     * @param <T>
     * @param info
     * @return null pass; otherwise reason
     */
    public <T extends AbstractFDRElement<T>> String checkValid(SubGroupFdrInfo<T> info, double factor, int minTDCount) {
        // make sure we have enough targets that we could theoretically thsi number of TD 
        if (info.resultTT * info.targetFDR < (double) minTDCount) {
            return "not enough TT";
        }

        if ((info.targetFDR < 1 && info.resultTT < info.resultDD) || info.resultTD < info.resultDD) {
            return "to many DD";
        }

        if ((info.resultDD + 0.00001) / (info.resultTD + 0.0001) > 1 - factor) {
            return "resolution to bad";
        }

        if (info.resultTT * info.targetFDR < factor * 10) {
            return "resolution to bad";
        }

        return null;

    }

    /**
     * is a higher score better than a lower score?
     *
     * @return the PSMScoreHighBetter
     */
    public boolean isPSMScoreHighBetter() {
        return PSMScoreHighBetter;
    }

    /**
     * is a higher score better than a lower score?
     *
     * @param PSMScoreHighBetter the PSMScoreHighBetter to set
     */
    public void setPSMScoreHighBetter(boolean PSMScoreHighBetter) {
        this.PSMScoreHighBetter = PSMScoreHighBetter;
    }

    /**
     * @return the targetPepDBSize
     */
    public double getTargetDBSize() {
        return targetPepDBSize;
    }

    /**
     * @param targetPepDBSize the targetPepDBSize to set
     */
    public void setTargetDBSize(double targetDBSize) {
        this.targetPepDBSize = targetDBSize;
    }

    /**
     * @return the decoyPepDBSize
     */
    public double getDecoyDBSize() {
        return decoyPepDBSize;
    }

    /**
     * @param decoyPepDBSize the decoyPepDBSize to set
     */
    public void setDecoyDBSize(double decoyDBSize) {
        this.decoyPepDBSize = decoyDBSize;
    }

    /**
     * @return the targetProtDBSize
     */
    public double getTargetProtDBSize() {
        return targetProtDBSize;
    }

    /**
     * @param targetProtDBSize the targetProtDBSize to set
     */
    public void setTargetProtDBSize(double targetProtDBSize) {
        this.targetProtDBSize = targetProtDBSize;
    }

    /**
     * @return the decoyProtDBSize
     */
    public double getDecoyProtDBSize() {
        return decoyProtDBSize;
    }

    /**
     * @param targetProtDBSize the targetProtDBSize to set
     */
    public void setTargetLinkDBSize(double targetLinkDBSize) {
        this.targetLinkDBSize = targetLinkDBSize;
    }

    /**
     * @param targetProtDBSize the targetProtDBSize to set
     */
    public void setDecoyLinkDBSize(double decoyLinkDBSize) {
        this.decoyLinkDBSize = decoyLinkDBSize;
    }

    /**
     * @return the decoyProtDBSize
     */
    public double getDecoyLinkDBSize() {
        return decoyLinkDBSize;
    }

    /**
     * @return the decoyProtDBSize
     */
    public double getTargetLinkDBSize() {
        return targetLinkDBSize;
    }

    /**
     * @param decoyProtDBSize the decoyProtDBSize to set
     */
    public void setDecoyProtDBSize(double decoyProtDBSize) {
        this.decoyProtDBSize = decoyProtDBSize;
    }

    /**
     * @return the minPepPerProteinGroup
     */
    public int getMinPepPerProteinGroup() {
        return minPepPerProteinGroup;
    }

    /**
     * @param minPepPerProteinGroup the minPepPerProteinGroup to set
     */
    public void setMinPepPerProteinGroup(int minPepPerProteinGroup) {
        this.minPepPerProteinGroup = minPepPerProteinGroup;
    }

    /**
     * @return the minPepPerProteinGroupLink
     */
    public int getMinPepPerProteinGroupLink() {
        return minPepPerProteinGroupLink;
    }

    /**
     * @param minPepPerProteinGroupLink the minPepPerProteinGroupLink to set
     */
    public void setMinPepPerProteinGroupLink(int minPepPerProteinGroupLink) {
        this.minPepPerProteinGroupLink = minPepPerProteinGroupLink;
    }

    /**
     * @return the minPepPerProteinGroupPair
     */
    public int getMinPepPerProteinGroupPair() {
        return minPepPerProteinGroupPair;
    }

    /**
     * @param minPepPerProteinGroupPair the minPepPerProteinGroupPair to set
     */
    public void setMinPepPerProteinGroupPair(int minPepPerProteinGroupPair) {
        this.minPepPerProteinGroupPair = minPepPerProteinGroupPair;
    }

    public String execClass() {
        return this.getClass().getName();
    }

    public void printUsage() {
        System.out.println("java " + execClass() + " " + argList());
        System.out.println(argDescription());
    }

    public String argList() {
        return ownArgList();
    }

    /**
     * the arguments handled by OfflineFDR itself - shared by all input types.
     * Static, so that subclasses can hide it with their own version without
     * changing what this class reports.
     */
    public static String ownArgList() {
        return "--lenghtgroups=A,B,C "
                + "--psmfdr=X "
                + "--pepfdr=X "
                + "--proteinfdr=X "
                + "--linkfdr=X "
                + "--ppifdr=X "
                + "--reportfactor=X"
                + "--maxProteinAmbiguity=X "
                + "--maxLinkAmbiguity=X "
                + "--minPeptidesPerLink=X "
                + "--minPeptidesPerProtein=X "
                + "--minPeptidesPerPPI=X "
                + "--minPeptideLength=X "
                + "--ignoregroups "
                + "--csvOutDir=X "
                + "--csvBaseName=X "
                + "--csvSummaryOnly "
                + "--singleSummary "
                + "--uniquePSMs= "
                + "--outputlocale= "
                + "--boost= "
                + "--boostbetween "
                + "--single-step-boost"
                + "--filter-consecutives"
                + "--mzidfirst"
                + "--mzidlast"
                + "--mzidemail"
                + "--mzidorg"
                + "--mzidaddr"
                + "--validitychecks"
                + "--validitymindecoy"
                + "--decoy-prefix"
                ;

    }

    public String argDescription() {
        return ownArgDescription();
    }

    /**
     * description of the arguments handled by OfflineFDR itself - shared by
     * all input types
     */
    public static String ownArgDescription() {
        return "--lengthgroups=A,B,C     how to group peptides by length\n"
                + "--psmfdr=X               the psm-fdr\n"
                + "                         can either be a single value or \n"
                + "                         a range (min,max,stepsize)\n"
                + "--pepfdr=X               the peptide pair fdr\n"
                + "                         can either be a single value or \n"
                + "                         a range (min,max,stepsize)\n"
                + "--proteinfdr=X           the protein pair fdr\n"
                + "                         can either be a single value or \n"
                + "                         a range (min,max,stepsize)\n"
                + "--linkfdr=X              residue pair fdr\n"
                + "                         can either be a single value or \n"
                + "                         a range (min,max,stepsize)\n"
                + "--ppifdr=X               protein pair fdr\n"
                + "                         can either be a single value or \n"
                + "                         a range (min,max,stepsize)\n"
                + "--reportfactor=X         is ignored\n"
                + "--maxProteinAmbiguity=X  any peptide that can be in more \n"
                + "                         then this number of proteins will\n"
                + "                         be ignored\n"
                + "--maxLinkAmbiguity=X     links that have more then this \n"
                + "                         number of possible residue\n"
                + "                         combinationswill be ignored\n"
                + "--minPeptidesPerLink=X   only links that have at least this \n"
                + "                         number of unique peptide pairs \n"
                + "                         supporting them will be considered\n"
                + "--minPeptidesPerProtein=X Only proteins that have at least\n"
                + "                         this number of unique peptide pairs\n"
                + "                         supporting them will be considered\n"
                + "--minPeptidesPerPPI=X    only protein pairs that have at \n"
                + "                         least this number of unique peptide\n"
                + "                         pairs supporting them will be \n"
                + "                         considered\n"
                + "--minPeptideLength=X     only accept psms where both peptides\n"
                + "                         have at least this many residues\n"
                + "--ignoregroups           don't do any grouping during FDR\n"
                + "                         calculation\n"
                + "--csvOutDir=X            where to write the output files\n"
                + "--csvBaseName=X          each file will be prepended with \n"
                + "                         this name\n"
                + "--csvSummaryOnly         don;t write the actuall results but\n"
                + "                         only the summary\n"
                + "--singleSummary          if fdrs where given in ranges all\n"
                + "                         summary files will be written into a\n"
                + "                         sinlge file\n"
                + "--uniquePSMs=X           filtr PSMs to unique PSMs \n"
                + "                         options are true,false,1,0\n"
                + "--outputlocale=          numbers in csv-files are writen \n"
                + "                         according to this locale\n"
                + "--boost=(pep|link|prot)  boost results on the given level\n"
                + "--boost-between          when boosting try to maximize betweens\n"
                + "--boost-selfbetween      when boosting first maximize self links,\n"
                + "                         then maximize betweens\n"
                + "--validitychecks         only accept subgroups that pass the validity check\n"
                + "--validitymindecoy=X     sub groups are considered invalid if\n"
                + "                         not at least X(default: 2) TD macthes\n"
                + "                         would be possible\n"
                + "--single-step-boost      if certain columns are found these are\n"
                + "                         used boosting as well. By default they\n"
                + "                         get used in a second round of boosting\n"
                + "                         everything is bossted together\n"
                + "--filter-consecutives    ignore any peptide pair that that could\n"
                + "                         be consecutive in a protein sequence\n"
                + "--ec-filter              currected version of mi-filter\n"
                + "--mzidfirst              mzIdentML Document Owner first name\n"
                + "--mzidlast               mzIdentML Document Owner last name\n"
                + "--mzidemail              mzIdentML Document email address\n"
                + "--mzidorg                mzIdentML Document Owner Organisation\n"
                + "--mzidaddr               mzIdentML Document Owner address\n"
                + "--decoy-prefix           prefix used to denote decoy accessions\n"
                + "                         auto (default) (REV_, RAN_, RANDOM_,\n"
                + "                         REVERSE_, SHUFFLE_ and DECOY_/DECOY: : are tried\n"
                + "                         none: decoys don't have accession prefix\n"
                ;

    }

    public boolean setOutputLocale(String locale) {
        locale = locale.toLowerCase();
        Locale sl = null;
        for (Locale l : Locale.getAvailableLocales()) {
            if (l.toString().toLowerCase().contentEquals(locale)) {
                setOutputLocale(l);
                return true;
            }
            if (l.getDisplayName().toLowerCase().contentEquals(locale)) {
                sl = l;
            }
            if (l.getCountry().toLowerCase().contentEquals(locale)) {
                sl = l;
            }
            if (l.getDisplayScript().toLowerCase().contentEquals(locale)) {
                sl = l;
            }
            if (l.getDisplayLanguage().toLowerCase().contentEquals(locale)) {
                sl = l;
            }
        }
        if (sl == null) {
            return false;
        }
        setOutputLocale(sl);
        return true;
    }

    public void setOutputLocale(Locale locale) {
        this.outputlocale = locale;
        this.numberFormat = NumberFormat.getInstance(locale);
        numberFormat = NumberFormat.getNumberInstance(locale);
        String envsetting = System.getenv("XIFDR_PRECISION");
        int maxDigits = (int)(envsetting == null ? 6.0 : Double.parseDouble(envsetting));
        numberFormat.setMaximumFractionDigits(maxDigits);
        // make sure we are not writing 1234 as 1,234
        numberFormat.setGroupingUsed(false);
        DecimalFormat fformat = (DecimalFormat) numberFormat;
        fformat.setGroupingUsed(false);
        DecimalFormatSymbols symbols=fformat.getDecimalFormatSymbols();
        // prevent some odd unicode errors
        symbols.setNaN("NaN");
        symbols.setInfinity("inf");
        fformat.setDecimalFormatSymbols(symbols);
//        fformat.setMaximumFractionDigits(6);
//        localNumberDecimalSeparator= ""+symbols.getDecimalSeparator();
    }

    protected String d2s(double d) {
        return numberFormat.format(d);
    }

    protected String i2s(int i) {
        return numberFormat.format(i);
    }

    /**
     * @return the psmFDRSetting
     */
    public double[] getPsmFDRSetting() {
        return psmFDRSetting;
    }

    /**
     * @param psmFDRSetting the psmFDRSetting to set
     */
    public void setPsmFDRSetting(double from, double to, double step) {
        this.psmFDRSetting = new double[]{from, to, step};
    }

    /**
     * @return the peptidePairFDRSetting
     */
    public double[] getPeptidePairFDRSetting() {
        return peptidePairFDRSetting;
    }

    /**
     * @param peptidePairFDRSetting the peptidePairFDRSetting to set
     */
    public void setPeptidePairFDRSetting(double from, double to, double step) {
        this.peptidePairFDRSetting = new double[]{from, to, step};
    }

    /**
     * @return the ProteinGroupFDRSetting
     */
    public double[] getProteinGroupFDRSetting() {
        return ProteinGroupFDRSetting;
    }

    /**
     * @param ProteinGroupFDRSetting the ProteinGroupFDRSetting to set
     */
    public void setProteinGroupFDRSetting(double from, double to, double step) {
        this.ProteinGroupFDRSetting = new double[]{from, to, step};
    }

    /**
     * @return the linkFDRSetting
     */
    public double[] getLinkFDRSetting() {
        return linkFDRSetting;
    }

    /**
     * @param linkFDRSetting the linkFDRSetting to set
     */
    public void setLinkFDRSetting(double from, double to, double step) {
        this.linkFDRSetting = new double[]{from, to, step};;
    }

    /**
     * @return the ppiFDRSetting
     */
    public double[] getPpiFDRSetting() {
        return ppiFDRSetting;
    }

    /**
     * @param ppiFDRSetting the ppiFDRSetting to set
     */
    public void setPpiFDRSetting(double from, double to, double step) {
        this.ppiFDRSetting = new double[]{from, to, step};
    }

    /**
     * @return the safetyFactorSetting
     */
    public double getSafetyFactorSetting() {
        return safetyFactorSetting;
    }

    /**
     * @param safetyFactorSetting the safetyFactorSetting to set
     */
    public void setSafetyFactorSetting(double safetyFactorSetting) {
        this.safetyFactorSetting = safetyFactorSetting;
    }

    /**
     * @return the ignoreGroupsSetting
     */
    public boolean isIgnoreGroupsSetting() {
        return ignoreGroupsSetting;
    }

    /**
     * @param ignoreGroupsSetting the ignoreGroupsSetting to set
     */
    public void setIgnoreGroupsSetting(boolean ignoreGroupsSetting) {
        this.ignoreGroupsSetting = ignoreGroupsSetting;
    }

    /**
     * @param summaryOnly when writing out put files only write the summary file
     */
    public void setCSVSummaryOnly(boolean summaryOnly) {
        this.csvSummaryOnly = summaryOnly;
    }

    /**
     * @param summaryOnly when writing out put files only write the summary file
     */
    public boolean getCSVSummaryOnly() {
        return this.csvSummaryOnly;
    }

    /**
     * @param summaryOnly when writing out put files only write the summary file
     */
    public void setCSVSingleSummary(boolean singleSummary) {
        this.singleSummary = singleSummary;
    }

    /**
     * @return the csvOutDirSetting
     */
    public String getCsvOutDirSetting() {
        return csvOutDirSetting;
    }

    /**
     * @param csvOutDirSetting the csvOutDirSetting to set
     */
    public void setCsvOutDirSetting(String csvOutDirSetting) {
        this.csvOutDirSetting = csvOutDirSetting;
    }

    /**
     * @return the csvOutBaseSetting
     */
    public String getCsvOutBaseSetting() {
        return csvOutBaseSetting;
    }

    /**
     * @param csvOutBaseSetting the csvOutBaseSetting to set
     */
    public void setCsvOutBaseSetting(String csvOutBaseSetting) {
        this.csvOutBaseSetting = csvOutBaseSetting;
    }

    /**
     * Reads a command-line value as a boolean.
     * @param value the text after "="
     * @return true for T, TRUE, Y, YES, +, 1 or -1 (case is ignored); false otherwise
     */
    protected static boolean isTrue(String value) {
        return value != null && value.trim().matches("(?i)^(T|1(\\.0*)?|-1(\\.0*)?|TRUE|Y|YES|\\+)$");
    }

    /**
     * Parses an FDR argument given in percent: either a single value or
     * "from,to,step".
     * @return {from, to, step} as fractions; a single value gives {v, v, 1}
     */
    private static double[] parseFDRRange(String value) {
        String[] parts = value.trim().split(",");
        if (parts.length == 1) {
            double fdr = Double.parseDouble(parts[0].trim()) / 100;
            return new double[]{fdr, fdr, 1};
        }
        if (parts.length != 3) {
            throw new IllegalArgumentException("FDR needs to be a single value or from,to,step: " + value);
        }
        return new double[]{
            Double.parseDouble(parts[0].trim()) / 100,
            Double.parseDouble(parts[1].trim()) / 100,
            Double.parseDouble(parts[2].trim()) / 100};
    }

    /**
     * How many decimal places are needed to write out the FDRs of an FDR
     * argument: the decimals of the given percentages plus 2, as they are
     * converted to fractions (e.g. 5 -> 2, 5.25 -> 4).
     */
    private static int fdrRangeDigits(String value) {
        int digits = 0;
        for (String part : value.trim().split(",")) {
            String p = part.trim();
            int dot = p.indexOf('.');
            if (dot >= 0) {
                digits = Math.max(digits, p.length() - dot - 1);
            }
        }
        return digits + 2;
    }

    public String[] parseArgs(String[] argv, FDRSettings settings) {
        ArrayList<String> unknown = new ArrayList<String>();
        FDRSettingsImpl defaults = new FDRSettingsImpl();
        int[] lengthgroups = new int[]{0};
        double[] psmFDR = new double[]{1, 1, 1};
        double[] pepFDR = new double[]{1, 1, 1};
        double[] protFDR = new double[]{1, 1, 1};
        double[] linkFDR = new double[]{1, 1, 1};
        double[] ppiFDR = new double[]{1, 1, 1};
        int maxLinkAmbiguity = defaults.MaxLinkAmbiguity;
        int maxProteinGroupAmbiguity = defaults.MaxProteinAmbiguity;
        int minPepPerLink = defaults.MinLinkPepCount;
        int minPepPerProtein = defaults.MinProteinPepCount;
        int minPepPerPPI = defaults.MinPPIPepCount;
        int minPepLength = defaults.MinPeptideLength;
        boolean ignoreGroups = false;
        boolean csvsummaryonly = false;
        boolean csvsinglesummary = false;
        String csvdir = null;
        String csvBase = null;
        int fdrDigits = commandlineFDRDigits;
        FDRLevel maximizeWhat = null;
        settings.doOptimize(null);
        settings.setBoostMode(FDRSettings.BoostMode.NONE);

        for (String arg : argv) {
            // option names are case-insensitive; values keep their case
            int eqIndex = arg.indexOf("=");
            boolean hasValue = eqIndex > 0;
            String argName = (hasValue ? arg.substring(0, eqIndex) : arg).toLowerCase();
            String argValue = hasValue ? arg.substring(eqIndex + 1) : null;

            if (hasValue && (argName.contentEquals("--lenghtgroups") || argName.contentEquals("--lengthgroups"))) {

                String[] slen = argValue.trim().split(",");
                lengthgroups = new int[slen.length];

                for (int i = 0; i < slen.length; i++) {
                    lengthgroups[i] = Integer.parseInt(slen[i]);
                }

            } else if (hasValue && (argName.contentEquals("--decoy-prefix") || argName.contentEquals("--decoyprefix"))) {
                String prefix = argValue;
                if (!(prefix.trim().isEmpty() || prefix.toLowerCase().trim().contentEquals("auto"))) {
                    Protein.DECOY_PREFIX = prefix;
                }
            } else if (hasValue && argName.contentEquals("--boost")) {
                String what = argValue.trim().toLowerCase();
                if (what.endsWith("s")) {
                    what = what.substring(0, what.length() - 1);
                }
                
                if (what.contentEquals("csm")
                        || what.contentEquals("psm")
                        || what.contentEquals("spectrum")) {
                    maximizeWhat = FDRLevel.PSM;
                } else if (what.contentEquals("pep")
                        || what.contentEquals("peptidepair")
                        || what.contentEquals("peppair")) {
                    maximizeWhat = FDRLevel.PEPTIDE_PAIR;
                } else if (what.contentEquals("link")
                        || what.contentEquals("residuepair")) {
                    maximizeWhat = FDRLevel.PROTEINGROUPLINK;
                } else if (what.contentEquals("prot")
                        || what.contentEquals("protein")
                        || what.contentEquals("proteinpair")
                        || what.contentEquals("ppi")) {
                    maximizeWhat = FDRLevel.PROTEINGROUPPAIR;
                } else {
                    throw new UnsupportedOperationException("Can't boost on " + what);
                }
                settings.doOptimize(maximizeWhat);
            } else if (!hasValue && argName.contentEquals("--boost-between")) {
                settings.setBoostMode(FDRSettings.BoostMode.BETWEEN);
            } else if (!hasValue && argName.contentEquals("--boost-selfbetween")) {
                settings.setBoostMode(FDRSettings.BoostMode.SELFBETWEEN);
            } else if (!hasValue && argName.contentEquals("--single-step-boost")) {
                settings.twoStepOptimization(false);

            } else if (hasValue && argName.contentEquals("--csvcharset")) {
                this.csvcharset = Charset.forName(argValue.trim());
            } else if (!hasValue && argName.contentEquals("--filter-consecutives")) {
                // "-C" is left to the subclasses (--crosslinkonly for DB input)
                settings.setFilterConsecutivePeptides(true);

            } else if (!hasValue && argName.contentEquals("--ec-filter")) {
                settings.setfilterBySelfAndMono(true);
                System.err.println("Enabling self and modified Filter (BETA-FEATURE)");
            } else if (hasValue && argName.contentEquals("--reportfactor")) {
                // ignored - kept for compatibility

            } else if (hasValue && argName.contentEquals("--psmfdr")) {
                psmFDR = parseFDRRange(argValue);
                fdrDigits = Math.max(fdrDigits, fdrRangeDigits(argValue));

            } else if (hasValue && argName.contentEquals("--pepfdr")) {
                pepFDR = parseFDRRange(argValue);
                fdrDigits = Math.max(fdrDigits, fdrRangeDigits(argValue));

            } else if (hasValue && argName.contentEquals("--proteinfdr")) {
                protFDR = parseFDRRange(argValue);
                fdrDigits = Math.max(fdrDigits, fdrRangeDigits(argValue));

            } else if (hasValue && argName.contentEquals("--linkfdr")) {
                linkFDR = parseFDRRange(argValue);
                fdrDigits = Math.max(fdrDigits, fdrRangeDigits(argValue));

            } else if (hasValue && argName.contentEquals("--ppifdr")) {
                ppiFDR = parseFDRRange(argValue);
                fdrDigits = Math.max(fdrDigits, fdrRangeDigits(argValue));

            } else if (hasValue && argName.contentEquals("--maxproteinambiguity")) {

                maxProteinGroupAmbiguity = Integer.parseInt(argValue.trim());

            } else if (hasValue && argName.contentEquals("--maxlinkambiguity")) {

                maxLinkAmbiguity = Integer.parseInt(argValue.trim());

            } else if (hasValue && argName.contentEquals("--minpeptidesperlink")) {

                minPepPerLink = Integer.parseInt(argValue.trim());

            } else if (hasValue && argName.contentEquals("--minpeptidesperprotein")) {

                minPepPerProtein = Integer.parseInt(argValue.trim());

            } else if (hasValue && argName.contentEquals("--minpeptidesperppi")) {

                minPepPerPPI = Integer.parseInt(argValue.trim());

            } else if (hasValue && argName.contentEquals("--minpeptidelength")) {

                minPepLength = Integer.parseInt(argValue.trim());

            } else if (!hasValue && argName.contentEquals("--ignoregroups")) {

                ignoreGroups = true;
            } else if (hasValue && argName.contentEquals("--csvoutdir")) {

                csvdir = argValue;
                if (csvBase == null) {
                    csvBase = "FDR";
                }

            } else if (hasValue && argName.contentEquals("--csvbasename")) {

                csvBase = argValue;
                if (csvdir == null) {
                    csvdir = ".";
                }

            } else if (!hasValue && argName.contentEquals("--csvsummaryonly")) {

                csvsummaryonly = true;

            } else if (!hasValue && argName.contentEquals("--singlesummary")) {

                csvsummaryonly = true;
                csvsinglesummary = true;

            } else if (hasValue && argName.contentEquals("--outputlocale")) {
                setOutputLocale(argValue.trim());

            } else if (!hasValue && argName.contentEquals("--validitychecks")) {
                settings.ignoreValidityChecks(false);

            } else if (hasValue && argName.contentEquals("--validitymindecoy")) {
                settings.setMinTD(Integer.parseInt(argValue.trim()));

            } else if (hasValue && argName.contentEquals("--uniquepsms")) {
                settings.setFilterToUniquePSM(isTrue(argValue));
            } else if (!hasValue && argName.contentEquals("--got-restarted")) {
                System.out.println("got restarted");
            } else {
                System.out.println(arg);
                unknown.add(arg);
            }

        }
        this.setLengthGroups(lengthgroups);

        commandlineFDRDigits = fdrDigits;
        setPsmFDRSetting(psmFDR[0], psmFDR[1], psmFDR[2]);
        settings.setPSMFDR(psmFDR[0]);
        setPeptidePairFDRSetting(pepFDR[0], pepFDR[1], pepFDR[2]);
        settings.setPeptidePairFDR(pepFDR[0]);
        setProteinGroupFDRSetting(protFDR[0], protFDR[1], protFDR[2]);
        settings.setProteinGroupFDR(protFDR[0]);
        setLinkFDRSetting(linkFDR[0], linkFDR[1], linkFDR[2]);
        settings.setProteinGroupLinkFDR(linkFDR[0]);
        setPpiFDRSetting(ppiFDR[0], ppiFDR[1], ppiFDR[2]);
        settings.setProteinGroupPairFDR(ppiFDR[0]);
        //setSafetyFactorSetting(reportfactor);
        //settings.setReportFactor(reportfactor);
        setIgnoreGroupsSetting(ignoreGroups);
        setCSVSummaryOnly(csvsummaryonly);
        setCSVSingleSummary(csvsinglesummary);
        setCsvOutBaseSetting(csvBase);
        setCsvOutDirSetting(csvdir);

        settings.setMaxLinkAmbiguity(maxLinkAmbiguity);
        settings.setMaxProteinAmbiguity(maxProteinGroupAmbiguity);
        setMinPepPerProteinGroup(minPepPerProtein);
        settings.setMinProteinPepCount(minPepPerProtein);
        setMinPepPerProteinGroupLink(minPepPerLink);
        settings.setMinLinkPepCount(minPepPerLink);
        setMinPepPerProteinGroupPair(minPepPerPPI);
        settings.setMinPPIPepCount(minPepPerPPI);
        setMinimumPeptideLength(minPepLength);
        settings.setMinPeptideLength(minPepLength);

        String[] ret = new String[unknown.size()];
        ret = unknown.toArray(ret);
        return ret;
    }

    protected void reset() {
        // reset the counts
        PeptidePair.PEPTIDEPAIRCOUNT = 0;
        ProteinGroup.PROTEINGROUPCOUNT = 0;
        ProteinGroupPair.PROTEINGROUPPAIRCOUNT = 0;
        ProteinGroupLink.LINKCOUNT = 0;

        m_linearPepCount = null;
        m_XLPepCount = null;
        m_linearPSMCount = null;
        m_XLPSMCount = null;

        for (PSM psm : getAllPSMs()) {
            psm.setFDRGroup();
            psm.getAdditionalFDRGroups().remove(psm.getRun());
            psm.getAdditionalFDRGroups().remove("" + psm.getScan());
            psm.setFDR(Double.MAX_VALUE);
            psm.setFdrPeptidePair(null);
            psm.reset();
        }

        for (Protein p : allProteins) {
            p.resetFDR();
        }

        for (Peptide p : allPeptides) {
            p.resetFDR();
        }

        if (groupPSMsByRun) {
            for (PSM psm : getAllPSMs()) {
                psm.getAdditionalFDRGroups().add(psm.getRun());
            }
        } else {
            for (PSM psm : getAllPSMs()) {
                psm.getAdditionalFDRGroups().remove(psm.getRun());
            }
        }
    }

    public abstract String getSource();

    protected String getPSMOutputLine(PSM psm, String seperator) {
        return RArrayUtils.toString(getPSMOutputLine(psm), seperator);
    }

    protected ArrayList<String> getPSMOutputLine(PSM pp) {
        PeptidePair pep = pp.getFdrPeptidePair();
        ProteinGroupLink l = pep != null ? pep.getFdrLink() : null;
        ProteinGroupPair ppi = l != null ? l.getFdrPPI() : null;

        Peptide pep1 = pp.getPeptide1();
        Peptide pep2 = pp.getPeptide2();

        ProteinGroup pg1 = pep1.getProteinGroup();
        ProteinGroup pg2 = pep2.getProteinGroup();

        int pepLink1 = pp.getPeptideLinkSite1();
        int pepLink2 = pp.getPeptideLinkSite2();

        int pepLength1 = pp.getPeptideLength1();
        int pepLength2 = pp.getPeptideLength2();

        String pepSeq1 = getPeptideSequence(pep1);
        String pepSeq2 = getPeptideSequence(pep2);

        StringBuilder sbaccessions = new StringBuilder();
        StringBuilder sbnames = new StringBuilder();
        StringBuilder sbdescriptions = new StringBuilder();
        StringBuilder sbPositions = new StringBuilder();
        StringBuilder sbProtLink = new StringBuilder();
        peptidePositionsToPSMOutString(pep1.getPositions(), sbaccessions, sbnames, sbdescriptions, sbPositions, sbProtLink, pepLink1);
        String accessions1 = sbaccessions.toString();
        String names1 = sbnames.toString();
        String descriptions1 = sbdescriptions.toString();
        String positons1 = sbPositions.toString();
        String proteinLinkPositons1 = pepLink1 > 0 ? sbProtLink.toString() : "";

        sbaccessions.setLength(0);
        sbnames.setLength(0);
        sbdescriptions.setLength(0);
        sbPositions.setLength(0);
        sbProtLink.setLength(0);
        peptidePositionsToPSMOutString(pep2.getPositions(), sbaccessions, sbnames, sbdescriptions, sbPositions, sbProtLink, pepLink2);
        String accessions2 = sbaccessions.toString();
        String names2 = sbaccessions.toString();
        String descriptions2 = sbdescriptions.toString();
        String positons2 = sbPositions.toString();
        String proteinLinkPositons2 = pepLink2 > 0 ? sbProtLink.toString() : "";

        String run = pp.getRun();
        String scan = pp.getScan();
        if (run == null) {
            run = "";
        }
        if (scan == null) {
            scan = "";
        }
        ArrayList<String> ret = new ArrayList<>(37);
        ret.add(pp.getPsmID());
        ret.add(run);
        ret.add(scan);
        ret.add(pp.getPeakListName() == null ? "" : pp.getPeakListName());
        ret.add(pp.getFileScanIndex() == null ? "" : i2s(pp.getFileScanIndex()));
        ret.add(accessions1);
        ret.add(names1);
        ret.add(descriptions1);
        ret.add(Boolean.toString(pep1.isDecoy()));
        ret.add(accessions2);
        ret.add(names2);
        ret.add(descriptions2);
        ret.add(Boolean.toString(pep2.isDecoy()));
        ret.add(pepSeq1);
        ret.add(pepSeq2);
        ret.add(positons1);
        ret.add(positons2);
        ret.add((pepLength1 == 0 ? "" : i2s(pepLength1)));
        ret.add((pepLength2 == 0 ? "" : i2s(pepLength2)));
        ret.add(i2s(pepLink1));
        ret.add(i2s(pepLink2));
        ret.add(proteinLinkPositons1);
        ret.add(proteinLinkPositons2);
        ret.add(i2s(pp.getCharge()));
        ret.add(pp.getCrosslinker());
        ret.add(Double.isNaN(pp.getCrosslinkerModMass()) ? "" : d2s(pp.getCrosslinkerModMass()));
        for (String name : extraColumns) {
            Object v = pp.getOtherInfo(name);
            if (v == null) {
                ret.add("");
            } else if (v instanceof Number) {
                ret.add(d2s(((Number) v).doubleValue()));
            } else  if (v.getClass().isArray()) {
                // if we have an array - try to expand that
                System.err.println(v.getClass().getComponentType());
                if (Number.class.isAssignableFrom(v.getClass().getComponentType())) {
                    // numeric ones we just filter convert to double values
                    StringBuilder sb = new StringBuilder();
                    for (Number n : (Number[])v) {
                        sb.append(";").append(d2s(n.doubleValue()));
                    }
                    if (sb.length()>0)
                        ret.add(sb.substring(1));
                    else
                        ret.add("");
                } else {
                    // everything else we filter through Object.toString()
                    StringBuilder sb = new StringBuilder();
                    for (Object n : (Object[])v) {
                        sb.append(";").append(n.toString());
                    }
                    if (sb.length()>0)
                        ret.add(sb.substring(1));
                    else
                        ret.add("");
                }
            } else {
                ret.add(v.toString());
            }
        }
        if (isNormalized() != Normalisation.None) {
            ret.add(d2s(pp.getOriginalScore()));
        }
        ret.add(d2s(pp.getScore()));
        ret.add(Boolean.toString(pp.isDecoy()));
        ret.add(Boolean.toString(pp.isTT()));
        ret.add(Boolean.toString(pp.isTD()));
        ret.add(Boolean.toString(pp.isDD()));
        ret.add(pp.getFDRGroup());
        ret.add(d2s(pp.getFDR()));
        ret.add(d2s(pp.getEstimatedFDR()));
        ret.add(d2s(pp.getPEP()));
        ret.add("");
        ret.add((pep == null ? "" : d2s(pep.getFDR())));
        ret.add((pp.getFdrProteinGroup1() == null ? "" : d2s(pp.getFdrProteinGroup1().getFDR())));
        ret.add((pp.getFdrProteinGroup2() == null ? "" : d2s(pp.getFdrProteinGroup2().getFDR())));
        ret.add((l == null ? "" : d2s(l.getFDR())));
        ret.add((ppi == null ? "" : d2s(ppi.getFDR())));
        ret.add((pep == null ? "" : i2s(pep.getPeptidePairID())));
        ret.add((l == null ? "" : i2s(l.getLinkID())));
        ret.add((ppi == null ? "" : i2s(ppi.getProteinGroupPairID())));
        ret.add(pp.getInfo());

        return ret;
    }

    protected void peptidePositionsToPSMOutString(HashMap<Protein, HashSet<Integer>> positions, StringBuilder sbaccessions, StringBuilder sbnames, StringBuilder sbdescriptions, StringBuilder sbPositions, StringBuilder sbProtLink, int peplink) {
        for (Protein p : positions.keySet()) {
            for (int i : positions.get(p)) {
                sbaccessions.append(";").append((p.isDecoy() ? "decoy:" : "") + p.getAccession());
                sbnames.append(";").append((p.isDecoy() ? "decoy:" : "")).append((p.getName() == null? "": p.getName()));
                sbdescriptions.append(";").append(p.isDecoy() ? "decoy" : p.getDescription());
                sbPositions.append(";").append(i2s(i));
                sbProtLink.append(";").append(i2s(i + peplink - 1));
            }
        }
        sbaccessions.deleteCharAt(0);
        sbnames.deleteCharAt(0);
        sbdescriptions.deleteCharAt(0);
        sbPositions.deleteCharAt(0);
        sbProtLink.deleteCharAt(0);
    }

    protected <T extends RandomAccess & Collection> String getPSMHeader(String seperator) {
        return RArrayUtils.toString(getPSMHeader(), seperator);
    }

    protected <T extends RandomAccess & Collection> ArrayList<String> getPSMHeader() {
        ArrayList<String> ret = new ArrayList<String>(RArrayUtils.toCollection(new String[]{"PSMID", "run", "scan", "PeakListFileName", "ScanId", "Protein1", "Name1", "Description1",
            "Decoy1", "Protein2", "Name2", "Description2", "Decoy2",
            "PepSeq1", "PepSeq2", "PepPos1", "PepPos2",
            "PeptideLength1", "PeptideLength2", "LinkPos1", "LinkPos2",
            "ProteinLinkPos1", "ProteinLinkPos2", "Charge", "Crosslinker", "CrosslinkerModMass"}));

        if (allPSMs.size() > 0 && PSM.getOtherInfoNames().length > 0) {
            extraColumns = new ArrayList<>(MyArrayUtils.toCollection(PSM.getOtherInfoNames()));
            extraColumns.sort(new Comparator<String>() {
                @Override
                public int compare(String arg0, String arg1) {
                    return arg0.compareTo(arg1);
                }
            });
            ret.addAll(extraColumns);
        } else {
            extraColumns = new ArrayList<>(0);
        }

        if (isNormalized() != Normalisation.None) {
            ret.add("Orignal Score");
        }

        ret.addAll(RArrayUtils.toCollection(new String[]{"Score",
            "isDecoy", "isTT", "isTD", "isDD", "fdrGroup", "fdr", "ifdr", "PEP",
            "", "PeptidePairFDR", "Protein1FDR", "Protein2FDR",
            "LinkFDR", "PPIFDR",
            "peptide pair id", "link id", "ppi id", "info"}));
        return ret;
    }
    
    protected ArrayList<String> getXLPepsHeader() {
        ArrayList<String> ret = new ArrayList<String>(RArrayUtils.toCollection(new String[]{
            "PeptidePairID",
            "PSMIDs",
            "Protein1",
            "Name1",
            "Description1",
            "Decoy1",
            "Protein2",
            "Name2",
            "Description2",
            "Decoy2",
            "Peptide1",
            "Peptide2",
            "Start1",
            "Start2",
            "FromSite",
            "ToSite",
            "FromProteinSite",
            "ToProteinSite",
            "psmID",
            "Crosslinker",
            "Score",
            "isDecoy",
            "isTT",
            "isTD",
            "isDD",
            "fdrGroup",
            "fdr",
            "ifdr",
            "PEP",
            "",
            "Protein1FDR",
            "Protein2FDR",
            "LinkFDR",
            "PPIFDR",
            "",
            "link id",
            "ppi id"}));
        for (String r : foundRuns.keySet()) {
            ret.add(r);
        }
        return ret;
    }
    

    protected ArrayList<String> getXiViewHeader() {
        ArrayList<String> ret = new ArrayList<String>(RArrayUtils.toCollection(new String[]{
            "PSMID",
            "RunName",
            "ScanNumber",
            "PeakListFileName",
            "ScanId",
            "Protein1",
            "Name1",
            "Description1",
            "Decoy 1",
            "Protein2",
            "Name2",
            "Description2",
            "Decoy 2",
            "PepSeq1",
            "PepSeq2",
            "PepPos1",
            "PepPos2",
            "LinkPos1",
            "LinkPos2",
            "ProteinSite1",
            "ProteinSite2",
            "Crosslinker",
            "CrosslinkerModMass",
            "Charge",
            "ExpMz",
            "CalcMz",
            "Score"
        }));
        return ret;
    }

    protected String getXiViewHeader(String seperator) {
        return RArrayUtils.toString(getXiViewHeader(), seperator);
    }

    protected ArrayList<String> getXiViewOutputLine(PSM pp) {
        
        PeptidePair pep = pp.getFdrPeptidePair();
        ProteinGroupLink l = pep != null ? pep.getFdrLink() : null;
        ProteinGroupPair ppi = l != null ? l.getFdrPPI() : null;

        Peptide pep1 = pp.getPeptide1();
        Peptide pep2 = pp.getPeptide2();

        ProteinGroup pg1 = pep1.getProteinGroup();
        ProteinGroup pg2 = pep2.getProteinGroup();

        int pepLink1 = pp.getPeptideLinkSite1();
        int pepLink2 = pp.getPeptideLinkSite2();

        int pepLength1 = pp.getPeptideLength1();
        int pepLength2 = pp.getPeptideLength2();

        String pepSeq1 = getPeptideSequence(pep1);
        String pepSeq2 = getPeptideSequence(pep2);

        StringBuilder sbaccessions = new StringBuilder();
        StringBuilder sbnames = new StringBuilder();
        StringBuilder sbdescriptions = new StringBuilder();
        StringBuilder sbPositions = new StringBuilder();
        StringBuilder sbProtLink = new StringBuilder();
        peptidePositionsToPSMOutString(pep1.getPositions(), sbaccessions, sbnames, sbdescriptions, sbPositions, sbProtLink, pepLink1);
        String accessions1 = sbaccessions.toString();
        String names1 = sbnames.toString();
        String descriptions1 = sbdescriptions.toString();
        String positons1 = sbPositions.toString();
        String proteinLinkPositons1 = pepLink1 > 0 ? sbProtLink.toString() : "";

        sbaccessions.setLength(0);
        sbnames.setLength(0);
        sbdescriptions.setLength(0);
        sbPositions.setLength(0);
        sbProtLink.setLength(0);
        peptidePositionsToPSMOutString(pep2.getPositions(), sbaccessions, sbnames, sbdescriptions, sbPositions, sbProtLink, pepLink2);
        String accessions2 = sbaccessions.toString();
        String names2 = sbaccessions.toString();
        String descriptions2 = sbdescriptions.toString();
        String positons2 = sbPositions.toString();
        String proteinLinkPositons2 = pepLink2 > 0 ? sbProtLink.toString() : "";

        String run = pp.getRun();
        String scan = pp.getScan();
        if (run == null) {
            run = "";
        }
        if (scan == null) {
            scan = "";
        }
        ArrayList<String> ret = new ArrayList<>(37);
        ret.add(pp.getPsmID());
        ret.add(run);
        ret.add(scan);
        ret.add(pp.getPeakListName() == null ? "" : pp.getPeakListName());
        ret.add(pp.getFileScanIndex() == null ? "" : i2s(pp.getFileScanIndex()));
        ret.add(accessions1);
        ret.add(pep1.isDecoy() ? "decoy" : names1 );
        ret.add(pep1.isDecoy() ? "decoy" : descriptions1);
        ret.add(Boolean.toString(pep1.isDecoy()));
        ret.add(accessions2);
        ret.add(pep2.isDecoy() ? "decoy" : names2);
        ret.add(pep2.isDecoy() ? "decoy" : descriptions2);
        ret.add(Boolean.toString(pep2.isDecoy()));
        ret.add(pepSeq1);
        ret.add(pepSeq2);
        ret.add(positons1);
        ret.add(positons2);
        //ret.add((pepLength1 == 0 ? "" : i2s(pepLength1)));
        //ret.add((pepLength2 == 0 ? "" : i2s(pepLength2)));
        ret.add(i2s(pepLink1));
        ret.add(i2s(pepLink2));
        ret.add(proteinLinkPositons1);
        ret.add(proteinLinkPositons2);
        ret.add(pp.getCrosslinker());
        ret.add(Double.isNaN(pp.getCrosslinkerModMass()) ? "" : d2s(pp.getCrosslinkerModMass()));
        ret.add(i2s(pp.getCharge()));
        ret.add(d2s(pp.getExperimentalMZ()));
        ret.add(d2s((pp.getCalcMass()/pp.getCharge()) + rappsilber.utils.Util.PROTON_MASS));
        ret.add(d2s(pp.getScore()));

        return ret;
    }
    
    protected String getXiViewOutputLine(PSM psm, String seperator) {
        return RArrayUtils.toString(getXiViewOutputLine(psm), seperator);
    }

    protected String getXLPepsHeader(String seperator) {
        return RArrayUtils.toString(getXLPepsHeader(), seperator);
    }

    protected String getLinearPepsHeader(String seperator) {
        return RArrayUtils.toString(getLinearPepsHeader(), seperator);
    }

    protected ArrayList<String> getLinearPepsHeader() {
        ArrayList<String> ret = new ArrayList<>();
        ret.add("PeptidePairID");
        ret.add("PSMIDs");
        ret.add("Protein");
        ret.add("Name");
        ret.add("Description");
        ret.add("Decoy");
        ret.add("Peptide");
        ret.add("psmID");
        ret.add("Score");
        ret.add("isDecoy");
        ret.add("fdrGroup");
        ret.add("fdr");
        ret.add("ifdr");
        ret.add("PEP");
        ret.add("");
        ret.add("ProteinFDR");
        for (String r : foundRuns.keySet()) {
            ret.add(r);
        }

        return ret;
    }

    protected String getLinearPepeptideOutputLine(PeptidePair pp, String seperator) {
        return RArrayUtils.toString(getLinearPepeptideOutputLine(pp), seperator);
    }

    protected ArrayList<String> getLinearPepeptideOutputLine(PeptidePair pp) {
        String[] psmids = pp.getPSMids();
        ProteinGroup pg1 = pp.getPeptide1().getProteinGroup();
        ArrayList<String> ret = new ArrayList<String>();

        //           "ID" + "PSMIDs" + "Protein" + "Decoy" +  "Peptide" +  "psmID" + "Score" + "isDecoy" + "fdrGroup" + "fdr" +  + "ProteinFDR");
        ret.add(i2s(pp.getPeptidePairID()));
        ret.add(RArrayUtils.toString(psmids, ";"));
        ret.add(pg1.accessions());
        ret.add(pg1.names());
        ret.add(pg1.descriptions());
        ret.add(Boolean.toString(pp.getPeptide1().isDecoy()));
        ret.add(getPeptideSequence(pp.getPeptide1()));
        ret.add(pp.getTopPSMIDs());
        ret.add(d2s(pp.getScore()));
        ret.add(Boolean.toString(pp.isDecoy()));
        ret.add(pp.getFDRGroup());
        ret.add(d2s(pp.getFDR()));
        ret.add(d2s(pp.getEstimatedFDR()));
        ret.add(d2s(pp.getPEP()));
        ret.add("");
        ret.add((pp.getFdrProteinGroup1() == null ? "" : d2s(pp.getFdrProteinGroup1().getFDR())));

        HashSet<String> linkRuns = new HashSet<>();
        HashMap<String, Double> runScore = new HashMap<>();

        for (PSM psm : pp.getAllPSMs()) {
            for (PSM upsm : psm.getRepresented()) {
                psmToRun(upsm, linkRuns, runScore);
            }
        }

        for (String r : foundRuns.keySet()) {
            Double d = runScore.get(r);
            if (d == null) {
                ret.add("");
            } else {
                ret.add(d2s(d));
            }
        }
        return ret;
    }

    protected String getXlPepeptideOutputLine(PeptidePair pp, String seperator) {
        return RArrayUtils.toString(getXlPepeptideOutputLine(pp), seperator);
    }

    protected ArrayList<String> getXlPepeptideOutputLine(PeptidePair pp) {
        ProteinGroupLink l = pp.getFdrLink();
        ProteinGroupPair ppi = l == null ? null : l.getFdrPPI();
        String[] psmids = pp.getPSMids();
        ProteinGroup pg1 = pp.getPeptide1().getProteinGroup();
        ProteinGroup pg2 = pp.getPeptide2().getProteinGroup();
        ArrayList<String> ret = new ArrayList<String>();
        StringBuilder sbaccessions = new StringBuilder();
        StringBuilder sbnames = new StringBuilder();
        StringBuilder sbdescriptions = new StringBuilder();
        StringBuilder sbPositions = new StringBuilder();
        StringBuilder sbProtLink = new StringBuilder();
        peptidePositionsToPSMOutString(pp.getPeptide1().getPositions(), sbaccessions, sbnames, sbdescriptions, sbPositions, sbProtLink, pp.getPeptideLinkSite1());
        String accessions1 = sbaccessions.toString();
        String names1 = sbnames.toString();
        String descriptions1 = sbdescriptions.toString();
        String positons1 = sbPositions.toString();
        String proteinLinkPositons1 = pp.getPeptideLinkSite1() > 0 ? sbProtLink.toString() : "";

        sbnames.setLength(0);
        sbaccessions.setLength(0);
        sbdescriptions.setLength(0);
        sbPositions.setLength(0);
        sbProtLink.setLength(0);
        peptidePositionsToPSMOutString(pp.getPeptide2().getPositions(), sbaccessions, sbnames, sbdescriptions, sbPositions, sbProtLink, pp.getPeptideLinkSite2());
        String accessions2 = sbaccessions.toString();
        String names2 = sbaccessions.toString();
        String descriptions2 = sbdescriptions.toString();
        String positons2 = sbPositions.toString();
        String proteinLinkPositons2 = pp.getPeptideLinkSite2() > 0 ? sbProtLink.toString() : "";
        //                    try {
        ret.add(i2s(pp.getPeptidePairID()));
        ret.add(RArrayUtils.toString(psmids, ";"));
        ret.add(accessions1);
        ret.add(names1);
        ret.add(descriptions1);
        ret.add("" + pp.getPeptide1().isDecoy());
        ret.add(accessions2);
        ret.add(names2);
        ret.add(descriptions2);
        ret.add("" + pp.getPeptide2().isDecoy());
        ret.add(getPeptideSequence(pp.getPeptide1()));
        ret.add(getPeptideSequence(pp.getPeptide2()));
        ret.add(positons1);
        ret.add(pp.getPeptide2() == Peptide.NOPEPTIDE || pp.getPeptide1() == Peptide.NOPEPTIDE ? "" : positons2);
        ret.add(pp.getPeptide2() == Peptide.NOPEPTIDE || pp.getPeptide1() == Peptide.NOPEPTIDE ? "" : i2s(pp.getPeptideLinkSite1()));
        ret.add(pp.getPeptide2() == Peptide.NOPEPTIDE || pp.getPeptide1() == Peptide.NOPEPTIDE ? "" : i2s(pp.getPeptideLinkSite2()));
        ret.add(pp.getPeptide2() == Peptide.NOPEPTIDE || pp.getPeptide1() == Peptide.NOPEPTIDE ? "" : proteinLinkPositons1);
        ret.add(pp.getPeptide2() == Peptide.NOPEPTIDE || pp.getPeptide1() == Peptide.NOPEPTIDE ? "" : proteinLinkPositons2);
        ret.add(pp.getTopPSMIDs());
        ret.add(pp.getCrosslinker());
        ret.add(d2s(pp.getScore()));
        ret.add("" + pp.isDecoy());
        ret.add("" + pp.isTT());
        ret.add("" + pp.isTD());
        ret.add("" + pp.isDD());
        ret.add(pp.getFDRGroup());
        ret.add(d2s(pp.getFDR()));
        ret.add(d2s(pp.getEstimatedFDR()));
        ret.add(d2s(pp.getPEP()));
        ret.add("");
        ret.add((pp.getFdrProteinGroup1() == null ? "" : d2s(pp.getFdrProteinGroup1().getFDR())));
        ret.add((pp.getFdrProteinGroup2() == null ? "" : d2s(pp.getFdrProteinGroup2().getFDR())));
        ret.add(l == null ? "" : d2s(l.getFDR()));
        ret.add(ppi == null ? "" : d2s(ppi.getFDR()));
        ret.add("");
        ret.add(l == null ? "" : i2s(l.getLinkID()));
        ret.add(ppi == null ? "" : i2s(ppi.getProteinGroupPairID()));

        HashSet<String> pepRuns = new HashSet<>();
        HashMap<String, Double> runScore = new HashMap<>();

        for (PSM psm : pp.getAllPSMs()) {
            for (PSM upsm : psm.getRepresented()) {
                psmToRun(upsm, pepRuns, runScore);
            }
        }

        for (String r : foundRuns.keySet()) {
            Double d = runScore.get(r);
            if (d == null) {
                ret.add("");
            } else {
                ret.add(d2s(d));
            }
        }

        return ret;
    }

    protected String getLinkOutputLine(ProteinGroupLink l, String seperator) {
        return RArrayUtils.toString(getLinkOutputLine(l), seperator);
    }

    protected ArrayList<String> getLinkOutputLine(ProteinGroupLink l) {
        int[] pepids = l.getPeptidePairIDs();
        String[] psmids = l.getPSMIDs();
        HashSet<String> linkRuns = new HashSet<>();
        HashMap<String, Double> runScore = new HashMap<>();

        ProteinGroupPair ppi = l.getFdrPPI();
        double top_pepfdr = Double.MAX_VALUE;
        double top_psmfdr = Double.MAX_VALUE;
        HashSet<String> xl = new HashSet<String>();
        for (PeptidePair pp : l.getPeptidePairs()) {
            if (pp.getFDR() < top_pepfdr) {
                top_pepfdr = pp.getFDR();
            }
            xl.add(pp.getCrosslinker());
            for (PSM psm : pp.getTopPSMs()) {
                if (psm.getFDR() < top_psmfdr) {
                    top_psmfdr = psm.getFDR();
                }
            }
            for (PSM psm : pp.getAllPSMs()) {
                for (PSM upsm : psm.getRepresented()) {
                    psmToRun(upsm, linkRuns, runScore);
                }
            }
        }
        ProteinGroup pg1 = l.getProteinGroup1();
        ProteinGroup pg2 = l.getProteinGroup2();
        ArrayList<String> ret = new ArrayList<String>();

        ret.add("" + i2s(l.getLinkID()));
        ret.add(RArrayUtils.toString(pepids, ";", numberFormat));
        ret.add(RArrayUtils.toString(psmids, ";"));
        ret.add(l.site1Accessions());
        ret.add(pg1.names());
        ret.add(l.site1Descriptions());
        ret.add("" + pg1.isDecoy());
        ret.add(l.site2Accessions());
        ret.add(pg2.names());
        ret.add(l.site2Descriptions());
        ret.add("" + pg2.isDecoy());
        ret.add(RArrayUtils.toString(l.site1Sites(), ";", numberFormat));
        ret.add(RArrayUtils.toString(l.site2Sites(), ";", numberFormat));
        ret.add(RArrayUtils.toString(xl, ";"));
        ret.add(d2s(l.getScore()));
        ret.add("" + l.isDecoy());
        ret.add("" + l.isTT());
        ret.add("" + l.isTD());
        ret.add("" + l.isDD());
        ret.add(i2s(psmids.length));
        ret.add(i2s(pepids.length));
        ret.add(l.getFDRGroup());
        ret.add(d2s(l.getFDR()));
        ret.add(d2s(l.getEstimatedFDR()));
        ret.add(d2s(l.getPEP()));
        for (String r : foundRuns.keySet()) {
            Double d = runScore.get(r);
            if (d == null) {
                ret.add("");
            } else {
                ret.add(d2s(d));
            }
        }
        ret.add("");
        ret.add(d2s(l.getProteinGroup1().getFDR()));
        ret.add(d2s(l.getProteinGroup2().getFDR()));
        ret.add(d2s(ppi.getFDR()));
        ret.add("");
        ret.add(d2s(top_pepfdr));
        ret.add(d2s(top_psmfdr));
        ret.add("");
        ret.add(d2s(ppi.getProteinGroupPairID()));
        return ret;
    }

    private void psmToRun(PSM psm, HashSet<String> linkRuns, HashMap<String, Double> runScore) {
        String r = psm.getRun();
        linkRuns.add(r);
        Double d = runScore.get(r);
        if (d == null || d < psm.getScore()) {
            runScore.put(r, psm.getScore());
        }
    }

    protected String getLinkOutputHeader(String seperator) {
        return RArrayUtils.toString(getLinkOutputHeader(), seperator);
    }

    protected ArrayList<String> getLinkOutputHeader() {
        ArrayList<String> ret = new ArrayList<String>();
        ret.add("LinkID");
        ret.add("PeptidePairIDs");
        ret.add("PSMIDs");
        ret.add("Protein1");
        ret.add("Name1");
        ret.add("Description1");
        ret.add("Decoy1");
        ret.add("Protein2");
        ret.add("Name2");
        ret.add("Description2");
        ret.add("Decoy2");
        ret.add("fromSite");
        ret.add("ToSite");
        ret.add("Croslinkers");
        ret.add("Score");
        ret.add("isDecoy");
        ret.add("isTT");
        ret.add("isTD");
        ret.add("isDD");
        ret.add("count PSMs");
        ret.add("count peptide pairs");
        ret.add("fdrGroup");
        ret.add("fdr");
        ret.add("ifdr");
        ret.add("PEP");

        for (String r : foundRuns.keySet()) {
            ret.add(r);
        }

        ret.add("");
        ret.add("Protein1FDR");
        ret.add("Protein2FDR");
        ret.add("PPIFDR");
        ret.add("");
        ret.add("top pep fdr");
        ret.add("top psm fdr");
        ret.add("");
        ret.add("PPI id");
        return ret;
    }

    protected String getPPIOutputHeader(String seperator) {
        return RArrayUtils.toString(getPPIOutputHeader(), seperator);
    }

    protected ArrayList<String> getPPIOutputHeader() {
        ArrayList<String> ret = new ArrayList<String>();
        ret.add("ProteinGroupPairID");
        ret.add("LinkIDs");
        ret.add("PeptidePairIDs");
        ret.add("PSMIDs");
        ret.add("Protein1");
        ret.add("Name1");
        ret.add("Description1");
        ret.add("isDecoy1");
        ret.add("Protein2");
        ret.add("Name2");
        ret.add("Description2");
        ret.add("isDecoy2");
        ret.add("Crosslinker");
        ret.add("Score");
        ret.add("isDecoy");
        ret.add("isTT");
        ret.add("isTD");
        ret.add("isDD");
        ret.add("count PSMs");
        ret.add("count peptide pairs");
        ret.add("count links");
        ret.add("fdrGroup");
        ret.add("fdr");
        ret.add("ifdr");
        ret.add("PEP");
        ret.add("");
        ret.add("top link fdr");
        ret.add("top peptide fdr");
        ret.add("top psm_fdr");
        for (String run : foundRuns.keySet()) {
            ret.add(run);
        }
        return ret;
    }

    protected String getPPIOutputLine(ProteinGroupPair pgp, String seperator) {
        return RArrayUtils.toString(getPPIOutputLine(pgp), seperator);
    }

    protected ArrayList<String> getPPIOutputLine(ProteinGroupPair pgp) {
        int[] pepids = pgp.getPeptidePairIDs();
        String[] psmids = pgp.getPSMIDs();
        int[] linkids = pgp.getLinkIDs();
        double top_linkfdr = Double.MAX_VALUE;
        double top_pepfdr = Double.MAX_VALUE;
        double top_psmfdr = Double.MAX_VALUE;
        HashSet<String> xl = new HashSet<>();
        HashMap<String, Double> runScore = new HashMap<>();
        HashSet<String> ppiRuns = new HashSet<>();
        
        for (ProteinGroupLink l : pgp.getLinks()) {
            if (l.getFDR() < top_linkfdr) {
                top_linkfdr = l.getFDR();
            }
            for (PeptidePair pp : l.getPeptidePairs()) {
                if (pp.getFDR() < top_pepfdr) {
                    top_pepfdr = pp.getFDR();
                }
                for (PSM psm : pp.getTopPSMs()) {
                    if (psm.getFDR() < top_psmfdr) {
                        top_psmfdr = psm.getFDR();
                    }
                }
                xl.add(pp.getCrosslinker());
                for (PSM psm : pp.getAllPSMs()) {
                    for (PSM upsm : psm.getRepresented()) {
                        psmToRun(upsm, ppiRuns, runScore);
                    }
                }
            }
        }
        ArrayList<String> ret = new ArrayList<String>();

        ret.add("" + pgp.getProteinGroupPairID());
        ret.add(RArrayUtils.toString(linkids, ";", numberFormat));
        ret.add(RArrayUtils.toString(pepids, ";", numberFormat));
        ret.add(RArrayUtils.toString(psmids, ";"));
        ret.add(pgp.getProtein1().accessions());
        ret.add(pgp.getProtein1().names());
        ret.add(pgp.getProtein1().descriptions());
        ret.add("" + pgp.getProtein1().isDecoy());
        ret.add(pgp.getProtein2().accessions());
        ret.add(pgp.getProtein2().names());
        ret.add(pgp.getProtein2().descriptions());
        ret.add("" + pgp.getProtein2().isDecoy());
        ret.add(RArrayUtils.toString(xl, ";"));
        ret.add(d2s(pgp.getScore()));
        ret.add("" + pgp.isDecoy());
        ret.add("" + pgp.isTT());
        ret.add("" + pgp.isTD());
        ret.add("" + pgp.isDD());
        ret.add(i2s(psmids.length));
        ret.add(i2s(pepids.length));
        ret.add(i2s(linkids.length));
        ret.add(pgp.getFDRGroup());
        ret.add(d2s(pgp.getFDR()));
        ret.add(d2s(pgp.getEstimatedFDR()));
        ret.add(d2s(pgp.getPEP()));
        ret.add("");
        ret.add(d2s(top_linkfdr));
        ret.add(d2s(top_pepfdr));
        ret.add(d2s(top_psmfdr));
        
        for (String r : foundRuns.keySet()) {
            Double d = runScore.get(r);
            if (d == null) {
                ret.add("");
            } else {
                ret.add(d2s(d));
            }
        }
        
        return ret;
    }

    protected ArrayList<String> getProteinGroupOutputHeader() {
        ArrayList<String> ret = new ArrayList<String>();
        ret.add("ProteinGroupID");
        ret.add("ProteinGroup");
        ret.add("Names");
        ret.add("Descriptions");
        ret.add("Sequence");
        ret.add("Crosslinker");
        ret.add("Score");
        ret.add("isDecoy");
        ret.add("isTT");
        ret.add("isTD");
        ret.add("isDD");
        ret.add("PSM IDs");
        ret.add("fdrGroup");
        ret.add("fdr");
        ret.add("ifdr");
        ret.add("PEP");
        for (String r : foundRuns.keySet()) {
            ret.add(r);
        }
        return ret;
    }

    protected ArrayList<String> getProteinGroupOutput(ProteinGroup pg) {
        ArrayList<Integer> pepids = new ArrayList<>();
        ArrayList<String> psmids = new ArrayList<>();
        HashSet<String> linkRuns = new HashSet<>();
        HashMap<String, Double> runScore = new HashMap<>();

        double top_pepfdr = Double.MAX_VALUE;
        double top_psmfdr = Double.MAX_VALUE;

        HashSet<String> crosslinker = new HashSet<>();
        for (PeptidePair pp : pg.getPeptidePairs()) {
            pepids.add(pp.getPeptidePairID());

            crosslinker.add(pp.getCrosslinker());
            if (pp.getFDR() < top_pepfdr) {
                top_pepfdr = pp.getFDR();
            }
            for (PSM psm : pp.getTopPSMs()) {
                if (psm.getFDR() < top_psmfdr) {
                    top_psmfdr = psm.getFDR();
                }
            }
            for (PSM psm : pp.getAllPSMs()) {
                for (PSM upsm : psm.getRepresented()) {
                    psmToRun(upsm, linkRuns, runScore);
                    psmids.add(upsm.getPsmID());
                }
            }
        }
        ArrayList<String> sequences = new ArrayList<>();
        for (Protein p : pg.getProteins()) {
            sequences.add(p.getSequence());
        }
        ArrayList<String> ret = new ArrayList<String>();
        ret.add(pg.ids());
        ret.add(pg.accessions());
        ret.add(pg.names());
        ret.add(pg.descriptions());
        ret.add(RArrayUtils.toString(sequences, ";"));
        ret.add(RArrayUtils.toString(crosslinker, ";"));
        ret.add(d2s(pg.getScore()));
        ret.add(pg.isDecoy() + "");
        ret.add(pg.isTT() + "");
        ret.add(pg.isTD() + "");
        ret.add(pg.isDD() + "");
        ret.add(RArrayUtils.toString(psmids, ";"));
        ret.add(pg.getFDRGroup());
        ret.add(pg.getFDR() + "");
        ret.add(pg.getEstimatedFDR() + "");
        ret.add(pg.getPEP() + "");
        for (String r : foundRuns.keySet()) {
            Double d = runScore.get(r);
            if (d == null) {
                ret.add("");
            } else {
                ret.add(d.toString());
            }
        }
        return ret;
    }

    protected ArrayList<String> getProteinGroupOutputHeader(boolean withBoostRound) {
        ArrayList<String> ret = getProteinGroupOutputHeader();
        if (withBoostRound)
            ret.add("BoostRound");
        return ret;
    }

    protected ArrayList<String> getProteinGroupOutput(ProteinGroup pg, String boostRound) {
        ArrayList<String> ret = getProteinGroupOutput(pg);
        ret.add(boostRound);
        return ret;
    }

    protected String getPeptideSequence(Peptide p) {
        return p.getSequence();
    }

    public PSM addMatch(String psmID, String run, String scan, Long pepid1, Long pepid2, String pepSeq1, String pepSeq2, int peplen1, int peplen2, int site1, int site2, Boolean isDecoy1, Boolean isDecoy2, int charge, double score, Long protid1, String accession1, String description1, Long protid2, String accession2, String description2, int pepPosition1, int pepPosition2, double peptide1score, double peptide2score, String isSpecialCase, String crosslinker) {
        return addMatch(psmID, run, scan, pepid1, pepid2, pepSeq1, pepSeq2, peplen1, peplen2, site1, site2, isDecoy1, isDecoy2, charge, score, protid1, accession1, description1, protid2, accession2, description2, pepPosition1, pepPosition2, "", "", peptide1score, peptide2score, isSpecialCase, crosslinker);
    }

    public PSM addMatch(String psmID, String run, String scan, Long pepid1, Long pepid2, String pepSeq1, String pepSeq2, int peplen1, int peplen2, int site1, int site2, Boolean isDecoy1, Boolean isDecoy2, int charge, double score, Long protid1, String accession1, String description1, Long protid2, String accession2, String description2, int pepPosition1, int pepPosition2, String Protein1Sequence, String Protein2Sequence, double peptide1score, double peptide2score, String isSpecialCase, String crosslinker) {
        PSM ret = addMatch(psmID, pepid1, pepid2, pepSeq1, pepSeq2, peplen1, peplen2, site1, site2, isDecoy1, isDecoy2, charge, score, protid1, accession1, description1, protid2, accession2, description2, pepPosition1, pepPosition2, Protein1Sequence, Protein2Sequence, peptide1score, peptide2score, isSpecialCase, crosslinker, run, scan);
        return ret;

    }

    public PSM addMatch(String psmID, Long pepid1, Long pepid2, String pepSeq1, String pepSeq2, int peplen1, int peplen2, int site1, int site2, Boolean isDecoy1, Boolean isDecoy2, int charge, double score, Long protid1, String accession1, String description1, Long protid2, String accession2, String description2, int pepPosition1, int pepPosition2, String Protein1Sequence, String Protein2Sequence, double peptide1score, double peptide2score, String isSpecialCase, String crosslinker, String run, String Scan) {
        boolean linear = pepSeq2 == null || pepSeq2.isEmpty() || pepSeq1 == null || pepSeq1.isEmpty();
        boolean internal = (!linear) && (accession1.contentEquals(accession2) || 
                ("REV_" + accession1).contentEquals(accession2) || accession1.contentEquals("REV_" + accession2) || 
                ("REVERSE_" + accession1).contentEquals(accession2) || accession1.contentEquals("REVERSE_" + accession2) || 
                ("DECOY_" + accession1).contentEquals(accession2) || accession1.contentEquals("DECOY_" + accession2) || 
                ("DECOY:" + accession1).contentEquals(accession2) || accession1.contentEquals("DECOY:" + accession2) || 
                ("RANDOM_" + accession1).contentEquals(accession2) || accession1.contentEquals("RANDOM_" + accession2) || 
                ("RAN_" + accession1).contentEquals(accession2) || accession1.contentEquals("RAN_" + accession2) ||
                (Protein.DECOY_PREFIX != null && (Protein.DECOY_PREFIX + accession1).contentEquals(accession2) || accession1.contentEquals(Protein.DECOY_PREFIX + accession2)));
        boolean between = !(linear || internal);
        Protein p1 = new Protein(protid1, accession1, description1, isDecoy1, linear, internal, between);

        if (Protein1Sequence != null && !Protein1Sequence.isEmpty()) {
            p1.setSequence(Protein1Sequence);
        }

        p1 = allProteins.register(p1);

        // isDecoy1/2 can be null (not given) - the protein then decided it from the accession
        Peptide pep1 = allPeptides.register(new Peptide(pepid1, pepSeq1, p1.isDecoy(), p1, pepPosition1, peplen1));
        Protein p2;
        Peptide pep2;

        if (linear) {
            p2 = Protein.NOPROTEIN;
            pep2 = Peptide.NOPEPTIDE;
        } else {
            p2 = new Protein(protid2, accession2, description2, isDecoy2, false, internal, between);
            if (Protein2Sequence != null && !Protein2Sequence.isEmpty()) {
                p2.setSequence(Protein2Sequence);
            }
            p2 = allProteins.register(p2);
            pep2 = allPeptides.register(new Peptide(pepid2, pepSeq2, p2.isDecoy(), p2, pepPosition2, peplen2));
        }
        PSM psm = addMatch(psmID, pep1, pep2, peplen1, peplen2, site1, site2, charge, score, p1, p2, pepPosition1, pepPosition2, peptide1score, peptide2score, isSpecialCase, crosslinker, run, Scan);

        return psm;
    }

    /**
     * @return the allPSMs
     */
    public SelfAddHashSet<PSM> getAllPSMs() {
        return allPSMs;
    }

    /**
     * @param allPSMs the allPSMs to set
     */
    public void setAllPSMs(SelfAddHashSet<PSM> allPSMs) {
        this.allPSMs = allPSMs;
    }

    /**
     * indicates, whether the psms went through a score normalisation
     *
     * @return the isNormalized
     */
    public Normalisation isNormalized() {
        return isNormalized;
    }

    /**
     * indicates, whether the psms went through a score normalisation
     *
     * @param isNormalized the isNormalized to set
     */
    public void setNormalised(Normalisation isNormalized) {
        this.isNormalized = isNormalized;
    }

    /**
     * We normalize psm-scores by median and MAD - but to go around some quirks
     * of our score propagation scores then get shifted so that the lowest score
     * is around one.
     *
     * @return the psmNormOffset
     */
    public double getPsmNormalizationOffset() {
        return psmNormOffset;
    }

    /**
     * We normalize psm-scores by median and MAD - but to go around some quirks
     * of our score propagation scores then get shifted so that the lowest score
     * is around one.
     *
     * @param psmNormOffset the psmNormOffset to set
     */
    public void setPsmNormalizationOffset(double psmNormOffset) {
        this.psmNormOffset = psmNormOffset;
    }

    /**
     * the version of xiFDR to be reported
     *
     * @return the xiFDRVersion
     */
    public static Version getXiFDRVersion() {
        if (xiFDRVersion == null) {
            xiFDRVersion = Version.parseEmbededVersion("xifdrproject.properties", "xifdr.version");
        }
        return xiFDRVersion;
    }

    /**
     * the version of xiFDR to be reported
     *
     * @param aXiFDRVersion the xiFDRVersion to set
     */
    public static void setXiFDRVersion(Version aXiFDRVersion) {
        xiFDRVersion = aXiFDRVersion;
    }

    /**
     * how many decoys does a fdr group need to have to be reported as result
     *
     * @return the minDecoys
     */
    public Integer getMinDecoys() {
        return minTDChance;
    }

    /**
     * how many decoys does a fdr group need to have to be reported as result
     *
     * @param minDecoys the minDecoys to set
     */
    public void setMinDecoys(Integer minDecoys) {
        check = new ValidityCheckImplement(0, minDecoys);
        calc.setValidityCheck(check);
        this.minTDChance = minDecoys;
    }

    public MaximisingStatus maximise(FDRSettings fdrSettings, OfflineFDR.FDRLevel level, final boolean between, final MaximizingUpdate stateUpdate) {
        return maximise(fdrSettings, level, between, stateUpdate, fdrSettings.twoStepOptimization());
    }

    public MaximisingStatus maximise(FDRSettings fdrSettings, OfflineFDR.FDRLevel level, final boolean between, final MaximizingUpdate stateUpdate, boolean twoStep) {
        if (twoStep
                && (fdrSettings.boostDeltaScore() || fdrSettings.boostMinFragments() || fdrSettings.boostPepCoverage())
                && (fdrSettings.boostPSMs() || fdrSettings.boostPeptidePairs() || fdrSettings.boostProteins() || fdrSettings.boostLinks()) 
                && level != FDRLevel.PSM) {
            FDRSettingsImpl step = new FDRSettingsImpl();
            step.setAll(fdrSettings);
            step.boostDeltaScore(false);
            step.boostMinFragments(false);
            step.boostPepCoverage(false);
            step.boostPeptideStubs(false);
            step.boostPeptideDoublets(false);

            MaximisingStatus res = maximiseInner(step, level, between, stateUpdate, Integer.MAX_VALUE);
            
            
            step.setPSMFDR(res.showPSMFDR);
            step.boostPSMs(false);
            step.setPeptidePairFDR(res.showPepFDR);
            step.boostPeptidePairs(false);
            step.setProteinGroupFDR(res.showProtFDR);
            step.boostProteins(false);
            step.setProteinGroupLinkFDR(res.showLinkFDR);
            step.boostLinks(false);
            step.boostMinScore(false);
            step.boostDeltaScore(fdrSettings.boostDeltaScore());
            step.boostMinFragments(fdrSettings.boostMinFragments());
            step.boostPepCoverage(fdrSettings.boostPepCoverage());
            step.boostPeptideStubs(fdrSettings.boostPeptideStubs());
            step.boostPeptideDoublets(fdrSettings.boostPeptideDoublets());
            res = maximiseInner(step, level, between, stateUpdate, Integer.MAX_VALUE);

            this.settings.boostMinScore(fdrSettings.boostMinScore());
            this.settings.boostPSMs(fdrSettings.boostPSMs());
            this.settings.boostPeptidePairs(fdrSettings.boostPeptidePairs());
            this.settings.boostProteins(fdrSettings.boostProteins());
            this.settings.boostLinks(fdrSettings.boostLinks());
            this.settings.boostDeltaScore(fdrSettings.boostDeltaScore());
            this.settings.boostMinFragments(fdrSettings.boostMinFragments());
            this.settings.boostPepCoverage(fdrSettings.boostPepCoverage());
            this.settings.boostPeptideStubs(fdrSettings.boostPeptideStubs());
            this.settings.boostPeptideDoublets(fdrSettings.boostPeptideDoublets());
            return res;
        } else {
            return maximiseInner(fdrSettings, level, between, stateUpdate,  Integer.MAX_VALUE);
        }
    }

    public MaximisingStatus maximiseInner(FDRSettings fdrSettings, OfflineFDR.FDRLevel level, final boolean between, final MaximizingUpdate stateUpdate, int maxrounds) {

        final FDRSettingsImpl settings = new FDRSettingsImpl();
        settings.setAll(fdrSettings);
        int maxCountDown = 4;

        try {
            int steps = settings.getBoostingSteps();
            StringBuffer sb = new StringBuffer();
            double maxDelta = 1;
            double maxPeptideCoverage = 1;

            // get some settings, that are constant for all calculations
            boolean ignoreGroups = this.ignoreGroupsSetting;

            // if minpepcoverage is 0 and we boost on it we can probably savly start ad 0.1
            if (settings.getMinPeptideCoverageFilter() == 0 && settings.boostPepCoverage()) {
//                settings.setMinPeptideCoverageFilter(0.01);
                maxPeptideCoverage = 0.8;
            }

            // also for delta score we can probably savly start as 0.05
            if (settings.boostDeltaScore()) {
//                if (settings.getMinDeltaScoreFilter() == 0) {
//                    settings.setMinDeltaScoreFilter(0.01);
//                }
                // there is probably no point in being more restrictive then 0.7 (even that is overkill)
                if (settings.getMinDeltaScoreFilter() < 0.6) {
                    maxDelta = 0.7;
                }
            }
            
            double maxscore = maxscore = -Double.MAX_VALUE;
            if (settings.boostMinScore()) {
                for (PSM psm : allPSMs) {
                    double psmScore = psm.getScore();
                    if (maxscore < psmScore && !Double.isInfinite(psmScore)) {
                        maxscore = psmScore;
                    }
                }
            } else {
                maxscore = settings.minScore();
            }

            final MaximizeLevelInfo minScore = new MaximizeLevelInfo(maxscore-settings.minScore(), settings.boostMinScore(), Math.min(steps,3));
            final MaximizeLevelInfo pepStubs = new MaximizeLevelInfoInteger(2-settings.getMinPeptideStubFilter(), settings.boostPeptideStubs(), Math.min(steps,3));
            final MaximizeLevelInfo pepDoublets = new MaximizeLevelInfoInteger(2-settings.getMinPeptideDoubletFilter(), settings.boostPeptideDoublets(), Math.min(steps,3));
            final MaximizeLevelInfo absPepCover = new MaximizeLevelInfoInteger(10-settings.getMinPeptideFragmentsFilter(), settings.boostMinFragments(), steps);
            final MaximizeLevelInfo deltaScore = new MaximizeLevelInfo(1 - settings.getMinDeltaScoreFilter(), 1 - maxDelta, settings.boostDeltaScore(), steps);
            final MaximizeLevelInfo pepCoverage = new MaximizeLevelInfo(1 - settings.getMinPeptideCoverageFilter(), 1 - maxPeptideCoverage, settings.boostPepCoverage(), steps);
            final MaximizeLevelInfo psmFDRInfo = new MaximizeLevelInfo(settings.getPSMFDR(), settings.boostPSMs(), steps);
            final MaximizeLevelInfo pepFDRInfo = new MaximizeLevelInfo(settings.getPeptidePairFDR(), settings.boostPeptidePairs() && level.compareTo(OfflineFDR.FDRLevel.PEPTIDE_PAIR) > 0, steps);
            final MaximizeLevelInfo protFDRInfo = new MaximizeLevelInfo(settings.getProteinGroupFDR(), settings.boostProteins() && level.compareTo(OfflineFDR.FDRLevel.PROTEINGROUP) > 0, steps);
            final MaximizeLevelInfo linkFDRInfo = new MaximizeLevelInfo(settings.getProteinGroupLinkFDR(), settings.boostLinks() && level.compareTo(OfflineFDR.FDRLevel.PROTEINGROUPLINK) > 0, steps);
            final MaximizeLevelInfo ppiFDRInfo = new MaximizeLevelInfo(settings.getProteinGroupPairFDR(), false, steps);
            final ArrayList<MaximizeLevelInfo> subScoreFilter = new ArrayList<>();
            MaximizeLevelInfo targetInfoFirst;

            switch (level) {
                case PSM:
                    targetInfoFirst = psmFDRInfo;
                    break;
                case PEPTIDE_PAIR:
                    targetInfoFirst = pepFDRInfo;
                    break;
                case PROTEINGROUP:
                    targetInfoFirst = protFDRInfo;
                    break;
                case PROTEINGROUPLINK:
                    targetInfoFirst = linkFDRInfo;
                    break;
                case PROTEINGROUPPAIR:
                    targetInfoFirst = ppiFDRInfo;
                    break;
                default:
                    targetInfoFirst = null;
                    break;
            }
            final MaximizeLevelInfo targetInfo = targetInfoFirst;

            boolean filterToUniquePSM = settings.filterToUniquePSM();

            double linkfdr;

            boolean optimizing = true;

            int maxCount = 0;
            int maxCountBetween = 0;

            int countDown = maxCountDown;

            int optimizingRound = 1;

            while (optimizing) {
                int lastMaxCount = maxCount;
                Logger.getLogger(this.getClass().getName()).log(Level.INFO, "Round " + optimizingRound++);

                Logger.getLogger(this.getClass().getName()).log(Level.INFO, "{0}{1}{2}{3}{4}{5}{6}{7}{8}Steps : {9}{10}", new Object[]{
                    pepStubs.boost ? "stubs from  :        " + (2 - pepStubs.fromFDR) + " to " + (2 - pepStubs.toFDR) + "\n" : "",
                    pepDoublets.boost ? "doublets from  :        " + (2 - pepDoublets.fromFDR) + " to " + (2 - pepDoublets.toFDR) + "\n" : "",
                    minScore.boost ? "minScoreFilter from  :        " + (maxscore - minScore.fromFDR) + " to " + (maxscore - minScore.toFDR) + "\n" : "",
                    deltaScore.boost ? "deltaFilter from  :        " + (1 - deltaScore.fromFDR) + " to " + (1 - deltaScore.toFDR) + "\n" : "",
                    pepCoverage.boost ? "PepCoverage from  :        " + (1 - pepCoverage.fromFDR) + " to " + (1 - pepCoverage.toFDR) + "\n" : "",
                    absPepCover.boost ? "Min Pep Frags from  :        " + (10 - absPepCover.fromFDR) + " to " + (10 - absPepCover.toFDR) + "\n" : "",
                    psmFDRInfo.boost ? "PSM fdr from  :        " + psmFDRInfo.fromFDR + " to " + psmFDRInfo.toFDR + "\n" : "",
                    pepFDRInfo.boost ? "Peptide pair fdr from  " + pepFDRInfo.fromFDR + " to " + pepFDRInfo.toFDR + "\n" : "",
                    protFDRInfo.boost ? "Protein-groupfdr from  " + protFDRInfo.fromFDR + " to " + protFDRInfo.toFDR + "\n" : "",
                    linkFDRInfo.boost ? "linkfdr from  " + linkFDRInfo.fromFDR + " to " + linkFDRInfo.toFDR + "\n" : "",
                    psmFDRInfo.steps + psmFDRInfo.stepChange, ""});
                FDRResult result = new FDRResult();

                // initialise subscore filter
                if (subScoreFilter.size() > 0) {
                    for (int c = 0; c < subScoreFilter.size(); c++) {
                        subScoreFilter.get(c).firstStep();
                    }
                }
                boolean optimzeSubScores = true;

                // find the combinations with the maximum number of ppis
                pepMinScoreLoop:
                for (minScore.firstStep(); minScore.doThisStep(); minScore.nextStep()) {
                    settings.minScore(maxscore - minScore.getCurrentFDR());
                    pepDoubletLoop:
                    for (pepDoublets.firstStep(); pepDoublets.doThisStep(); pepDoublets.nextStep()) {
                        settings.setMinPeptideDoubletFilter(2 - (int) Math.round(pepDoublets.getCurrentFDR()));
                        pepStubsLoop:
                        for (pepStubs.firstStep(); pepStubs.doThisStep(); pepStubs.nextStep()) {
                            settings.setMinPeptideStubFilter(2 - (int) Math.round(pepStubs.getCurrentFDR()));
                            deltaScoreloop:
                            for (deltaScore.firstStep(); deltaScore.doThisStep(); deltaScore.nextStep()) {
                                settings.setMinDeltaScoreFilter(1 - deltaScore.getCurrentFDR());
                                pepFragsloop:
                                for (absPepCover.firstStep(); absPepCover.doThisStep(); absPepCover.nextStep()) {
                                    settings.setMinPeptideFragmentsFilter(10 - (int) Math.round(absPepCover.getCurrentFDR()));
                                    pepCoverageloop:
                                    for (pepCoverage.firstStep(); pepCoverage.doThisStep(); pepCoverage.nextStep()) {
                                        settings.setMinPeptideCoverageFilter(1 - pepCoverage.getCurrentFDR());

                                        psmloop:
                                        for (psmFDRInfo.firstStep(); psmFDRInfo.doThisStep(); psmFDRInfo.nextStep()) {

                                            settings.setPSMFDR(psmFDRInfo.getCurrentFDR());
                                            this.calculatePSMFDR(true, ignoreGroups, result, settings);
                                            psmFDRInfo.setCountsPrefilter(result.getPsmFDR());

                                            if (stopMaximizing) {
                                                break pepMinScoreLoop;
                                            }
                                            // if we don't get PSM - stop looking at later stages
                                            if (result.getPsmFDR().getResultCount() == 0) {
                                                break psmloop;
                                            }

                                            peploop:
                                            for (pepFDRInfo.firstStep(); pepFDRInfo.doThisStep(); pepFDRInfo.nextStep()) {
                                                // we can skip any steps that would not reduce the peptide FDR below what is already in the input
                                                // calculate peptide level fdr
                                                protloop:
                                                for (protFDRInfo.firstStep(); protFDRInfo.doThisStep(); protFDRInfo.nextStep()) {

                                                    settings.setPeptidePairFDR(pepFDRInfo.getCurrentFDR());
                                                    this.calculatePeptidePairFDR(true, result, settings, ignoreGroups);

                                                    // if we don't get peptide pairs - stop looking at later stages
                                                    if (result.getPeptidePairFDR().getResultCount() == 0) {
                                                        break peploop;
                                                    }
                                                    pepFDRInfo.setCountsPrefilter(result.getPeptidePairFDR());

                                                    if (stopMaximizing) {
                                                        break pepMinScoreLoop;
                                                    }

                                                    // calculate protein level fdr
                                                    settings.setProteinGroupFDR(protFDRInfo.getCurrentFDR());
                                                    this.calculateProteinGroupFDR(ignoreGroups, true, settings, result);

                                                    if (result.getProteinGroupFDR().getResultCount() == 0) {
                                                        break protloop;
                                                    }
                                                    protFDRInfo.setCountsPrefilter(result.getProteinGroupFDR());

                                                    // cut down the peptides by proteins                           
                                                    this.filterFDRPeptidePairsByFDRProteinGroups(result);

                                                    if (stopMaximizing) {
                                                        break pepMinScoreLoop;
                                                    }

                                                    linkloop:
                                                    for (linkFDRInfo.firstStep(); linkFDRInfo.doThisStep(); linkFDRInfo.nextStep()) {

                                                        // calculate links
                                                        settings.setProteinGroupLinkFDR(linkFDRInfo.getCurrentFDR());
                                                        this.calculateLinkFDR(ignoreGroups, true, settings, result);
                                                        linkFDRInfo.setCountsPrefilter(result.getProteinGroupLinkFDR());

                                                        if (result.getProteinGroupLinkFDR().getResultCount() == 0) {
                                                            break linkloop;
                                                        }

                                                        if (stopMaximizing) {
                                                            break pepMinScoreLoop;
                                                        }

                                                        settings.setProteinGroupPairFDR(ppiFDRInfo.getCurrentFDR());
                                                        this.calculateProteinGroupPairFDR(ignoreGroups, true, settings, result);

                                                        if (result.getProteinGroupPairFDR().getResultCount() == 0) {
                                                            break linkloop;
                                                        }
                                                        // now we need to filter down to the required level
                                                        this.filterFDRLinksByFDRProteinGroupPairs(result);
                                                        this.filterFDRPeptidePairsByFDRProteinGroupLinks(result);
                                                        this.filterFDRProteinGroupsByFDRPeptidePairs(result);

                                                        // how many links do we now have?
                                                        pepCoverage.setCounts(result.getPsmFDR());
                                                        absPepCover.setCounts(result.getPsmFDR());
                                                        deltaScore.setCounts(result.getPsmFDR());
                                                        minScore.setCounts(result.getPsmFDR());
                                                        psmFDRInfo.setCounts(result.getPsmFDR());
                                                        pepFDRInfo.setCounts(result.getPeptidePairFDR());
                                                        protFDRInfo.setCounts(result.getProteinGroupFDR());
                                                        linkFDRInfo.setCounts(result.getProteinGroupLinkFDR());
                                                        ppiFDRInfo.setCounts(result.getProteinGroupPairFDR());

                                                        int count = targetInfo.count;
                                                        int countBetween = targetInfo.countBetween;
                                                        if (count == 0 && maxCount <= targetInfo.countPreFilter) {
                                                            count = targetInfo.countPreFilter;
                                                        }
                                                        if (countBetween == 0 && maxCountBetween <= targetInfo.countBetweenPreFilter) {
                                                            countBetween = targetInfo.countBetweenPreFilter;
                                                        }

                                                        // is it a new best?
                                                        if (((between
                                                                && ((countBetween > maxCountBetween && (count - countBetween > 0 || maxCount - maxCountBetween == 0)))
                                                                || (countBetween == maxCountBetween && count > maxCount)))
                                                                || (!between && count > maxCount)) {
                                                            maxCount = count;
                                                            maxCountBetween = countBetween;

                                                            minScore.setNewMaxFDR();
                                                            deltaScore.setNewMaxFDR();
                                                            absPepCover.setNewMaxFDR();
                                                            pepCoverage.setNewMaxFDR();
                                                            psmFDRInfo.setNewMaxFDR();
                                                            pepFDRInfo.setNewMaxFDR();
                                                            protFDRInfo.setNewMaxFDR();
                                                            linkFDRInfo.setNewMaxFDR();
                                                            protFDRInfo.setNewMaxFDR();
                                                            pepStubs.setNewMaxFDR();
                                                            pepDoublets.setNewMaxFDR();

                                                            // record that we found a new top
                                                            String message = "link count, " + linkFDRInfo.count + "(" + linkFDRInfo.countBetween + " between), Protein Pairs, " + ppiFDRInfo.count + "(" + ppiFDRInfo.countBetween + " between)";
                                                            if (linkFDRInfo.boost) {
                                                                message = "link fdr, " + (linkFDRInfo.getCurrentFDR()) + ", " + message;
                                                            }
                                                            if (protFDRInfo.boost) {
                                                                message = "prot fdr, " + (protFDRInfo.getCurrentFDR()) + ", " + message;
                                                            }
                                                            if (pepFDRInfo.boost) {
                                                                message = "pep fdr, " + (pepFDRInfo.getCurrentFDR()) + ", " + message;
                                                            }
                                                            if (psmFDRInfo.boost) {
                                                                message = "psm fdr, " + (psmFDRInfo.getCurrentFDR()) + ", " + message;
                                                            }
                                                            if (pepCoverage.boost) {
                                                                message = "PepCoverage, " + (1 - pepCoverage.getCurrentFDR()) + ", " + message;
                                                            }
                                                            if (absPepCover.boost) {
                                                                message = "min Fragmenst, " + (10 - absPepCover.getCurrentFDR()) + ", " + message;
                                                            }
                                                            if (deltaScore.boost) {
                                                                message = "deltascore, " + (1 - deltaScore.getCurrentFDR()) + ", " + message;
                                                            }
                                                            if (minScore.boost) {
                                                                message = "minscore, " + (maxscore - minScore.getCurrentFDR()) + ", " + message;
                                                            }
                                                            if (pepDoublets.boost) {
                                                                message = "min peptides with doublets, " + (2 - pepDoublets.getCurrentFDR()) + ", " + message;
                                                            }
                                                            if (pepStubs.boost) {
                                                                message = "min peptides with Stubs, " + (2 - pepStubs.getCurrentFDR()) + ", " + message;
                                                            }

                                                            // String message = "psmfdr, " + psmFDRInfo.currentFDR + " , pepfdr, " + pepFDRInfo.currentFDR + " ,protfdr, " + protFDRInfo.currentFDR + ", link count, " + linkFDRInfo.count + "(" + linkFDRInfo.countBetween + " between), Protein Pairs, " + ppiFDRInfo.count + "(" + ppiFDRInfo.countBetween + " between)";
                                                            sb.append(message + "\n");
                                                            Logger.getLogger(this.getClass().getName()).log(Level.INFO, sb.toString());

                                                            // forward the values to the gui
                                                            final double showDelta = (1 - deltaScore.getCurrentFDR());
                                                            final double showMinScore = (maxscore - minScore.getCurrentFDR());
                                                            final double showPepCoverage = (1 - pepCoverage.getCurrentFDR());
                                                            final int showMinFrags = (int) Math.round((10 - absPepCover.getCurrentFDR()));
                                                            final int showMinStubs = (int) Math.round((2 - pepStubs.getCurrentFDR()));
                                                            final int showMinDoublets = (int) Math.round((2 - pepDoublets.getCurrentFDR()));
                                                            final double showPSMFDR = psmFDRInfo.getCurrentFDR();
                                                            final double showPepFDR = pepFDRInfo.getCurrentFDR();
                                                            final double showProtFDR = protFDRInfo.getCurrentFDR();
                                                            final double showLinkFDR = linkFDRInfo.getCurrentFDR();
                                                            final double showPSMCount = psmFDRInfo.count;
                                                            final double showPepCount = pepFDRInfo.count;
                                                            final double showProtCount = protFDRInfo.countLinear;
                                                            final double showLinkCount = linkFDRInfo.count;
                                                            final double showPPICount = ppiFDRInfo.count;
                                                            final double showLinkCountBetween = linkFDRInfo.countBetween;
                                                            final double showPPICountBetween = ppiFDRInfo.countBetween;
                                                            final double showLinkCountBetweenPreFilter = linkFDRInfo.countBetweenPreFilter;
                                                            final double showLinkCountPreFilter = linkFDRInfo.countPreFilter;
                                                            final MaximisingStatus state = new MaximisingStatus();
                                                            state.showMinScore = showMinScore;
                                                            state.showDelta = showDelta;
                                                            state.showMinFrags = showMinFrags;
                                                            state.showMinStubs = showMinStubs;
                                                            state.showMinDoublets = showMinDoublets;
                                                            state.showPepCoverage = showPepCoverage;
                                                            state.showPSMFDR = showPSMFDR;
                                                            state.showPepFDR = showPepFDR;
                                                            state.showProtFDR = showProtFDR;
                                                            state.showLinkFDR = showLinkFDR;

                                                            state.showPSMCount = showPSMCount + "";
                                                            state.showPepCount = showPepCount + "";
                                                            state.showProtCount = showProtCount + "";
                                                            state.showLinkCount = showLinkCount + (showLinkCount == 0 ? "(before PPI:" + showLinkCountPreFilter + ")" : "");
                                                            state.showLinkCountBetween = showLinkCountBetween + (showLinkCountBetween == 0 ? "(before PPI:" + showLinkCountBetweenPreFilter + ")" : "");

                                                            state.showPPICount = showPPICount + "";
                                                            state.showPPICountBetween = showPPICountBetween + "";
                                                            state.resultCount = maxCount;
                                                            state.resultCountBetween = maxCountBetween;
                                                            stateUpdate.setStatus(state);
                                                        } else if (count == maxCount || (between && countBetween == maxCountBetween)) {
                                                            minScore.setEqualFDR();
                                                            deltaScore.setEqualFDR();
                                                            pepStubs.setEqualFDR();
                                                            pepDoublets.setEqualFDR();
                                                            absPepCover.setEqualFDR();
                                                            pepCoverage.setEqualFDR();
                                                            psmFDRInfo.setEqualFDR();
                                                            pepFDRInfo.setEqualFDR();
                                                            protFDRInfo.setEqualFDR();
                                                            linkFDRInfo.setEqualFDR();
                                                            ppiFDRInfo.setEqualFDR();
                                                        }

                                                        if (stopMaximizing) {
                                                            break deltaScoreloop;
                                                        }
                                                    }

                                                }

                                            }

                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                stateUpdate.setStatusText("Max Round: " + optimizingRound + " - " + maxCount + " matches");

                // no improvement for the last few rounds?
                if ((maxCount == lastMaxCount && --countDown == 0) || stopMaximizing || optimizingRound > maxrounds) {
                    optimizing = false;
                    Logger.getLogger(this.getClass().getName()).log(Level.INFO, sb.toString());
//                    FDRResult ret = this.calculateFDR(psmFDRInfo.maximumFDR, pepFDRInfo.maximumFDR, protFDRInfo.maximumFDR, linkFDRInfo.maximumFDR, ppiFDRInfo.maximumFDR, 10000, ignoreGroups, true, filterToUniquePSM);
                    settings.minScore(maxscore - minScore.maximumFDR);
                    settings.setMinDeltaScoreFilter(1 - deltaScore.maximumFDR);
                    settings.setMinPeptideCoverageFilter(1 - pepCoverage.maximumFDR);
                    settings.setMinPeptideFragmentsFilter(10 - (int) Math.round(absPepCover.maximumFDR));
                    settings.setMinPeptideStubFilter(2 - (int) Math.round(pepStubs.maximumFDR));
                    settings.setMinPeptideDoubletFilter(2 - (int) Math.round(pepDoublets.maximumFDR));
                    settings.setPSMFDR(psmFDRInfo.maximumFDR);
                    settings.setPeptidePairFDR(pepFDRInfo.maximumFDR);
                    settings.setProteinGroupFDR(protFDRInfo.maximumFDR);
                    settings.setProteinGroupLinkFDR(linkFDRInfo.maximumFDR);
                    settings.setProteinGroupPairFDR(ppiFDRInfo.maximumFDR);
                    FDRResult ret = this.calculateFDR(settings, true);

                    final int foundCount = maxCount;
                    MaximisingStatus res = new MaximisingStatus();
                    res.showMinScore = (maxscore - minScore.maximumFDR);
                    res.showDelta = (1 - deltaScore.maximumFDR);
                    res.showMinFrags = (10 - (int) Math.round(absPepCover.maximumFDR));
                    res.showMinStubs = (2 - (int) Math.round(pepStubs.maximumFDR));
                    res.showMinDoublets = (2 - (int) Math.round(pepDoublets.maximumFDR));
                    res.showPepCoverage = (1 - pepCoverage.maximumFDR);
                    res.showPSMFDR = psmFDRInfo.maximumFDR;
                    res.showPepFDR = pepFDRInfo.maximumFDR;
                    res.showProtFDR = protFDRInfo.maximumFDR;
                    res.showLinkFDR = linkFDRInfo.maximumFDR;
                    res.result = ret;
                    res.resultCount = maxCount;
                    res.resultCountBetween = maxCountBetween;

                    if (pepCoverage.maximumFDR < 1) {
                        PSMFilter f = new SingleSubScoreFilter("minPepCoverage", 1 - pepCoverage.maximumFDR, true);
                        setPrefilteredPSMs(f.filter(getAllPSMs()));
                        //if (getPrefilteredPSMs().size() < 50) {
                        //    break;
                        //}
                    } else {
                        setPrefilteredPSMs(null);
                    }

                    stopMaximizing = false;

                    stateUpdate.setStatus(res);

                    return res;

                } else {
                    if (maxCount > lastMaxCount) {
                        // yes we improved
                        countDown = maxCountDown;
                    } else {
                        stateUpdate.setStatusText("Max Link Round: " + optimizingRound + " - " + maxCount + " links - count down: " + countDown);

                    }
                    // so see if we make the resoltuion finer
                    // can we get a better result?
                    boolean startLow = false;
                    int stepChange = 0;
                    if (countDown == 2) {
                        startLow = true;
                        stepChange = 1;
                    }
                    if (countDown == 1) {
                        stepChange = 1;
                    }
                    minScore.calcNextFDRRange(startLow, stepChange);
                    deltaScore.calcNextFDRRange(startLow, stepChange);
                    absPepCover.calcNextFDRRange(startLow, stepChange);
                    pepStubs.calcNextFDRRange(startLow, stepChange);
                    pepDoublets.calcNextFDRRange(startLow, stepChange);
                    pepCoverage.calcNextFDRRange(startLow, stepChange);
                    psmFDRInfo.calcNextFDRRange(startLow, stepChange);
                    pepFDRInfo.calcNextFDRRange(startLow, stepChange);
                    linkFDRInfo.calcNextFDRRange(startLow, stepChange);
                    protFDRInfo.calcNextFDRRange(startLow, stepChange);
                    ppiFDRInfo.calcNextFDRRange(startLow, stepChange);

                }

            }
        } catch (Exception ex) {
            Logger.getLogger(this.getClass().getName()).log(Level.SEVERE, "Error maximizing links", ex);
            stateUpdate.reportError("Error maximizing", ex);
        }
        return null;

    }

    /**
     * Runs two synchronised grid searches over the link- and PPI-FDR cutoffs:
     * one that maximises the number of Self matches passing FDR at the given
     * target {@code level}, and one that maximises the number of Between
     * matches. All upstream settings (PSM FDR, peptide-pair FDR, protein-group
     * FDR and the prefilters feeding {@link #calculateProteinGroupFDR}) are
     * shared between both searches; only the link/PPI FDR cutoffs (and their
     * downstream filtering) are allowed to diverge.
     *
     * The two resulting {@link FDRResult}s are merged via
     * {@link #mergeSelfBetweenResults(FDRResult, FDRResult)}: Self/linear/
     * LinearSelf groups come from the self-optimised run, Between(-only)
     * groups come from the between-optimised run.
     *
     * Only {@link FDRLevel#PROTEINGROUPLINK} and {@link FDRLevel#PROTEINGROUPPAIR}
     * are supported as target levels.
     *
     * <p><b>Note:</b> Linear (non-crosslinked) PSMs are excluded from both rounds because
     * they satisfy neither {@code isInternal()} nor {@code isBetween()}. Protein-group support
     * from linear peptides is therefore not carried into the dual-boost result. Use the standard
     * {@link #maximise} path if linear-peptide evidence must be retained.
     */
    public DualMaximisingStatus maximiseDualSelfBetween(FDRSettings fdrSettings, OfflineFDR.FDRLevel level, final MaximizingUpdate stateUpdate) {

        if (level != FDRLevel.PROTEINGROUPLINK && level != FDRLevel.PROTEINGROUPPAIR) {
            throw new IllegalArgumentException("Dual self/between boosting is only supported for the Link and Protein-Pair levels");
        }

        // --- Round 1: self-only, maximise Self link/PPI count ---
        FDRSettingsImpl selfSettings = new FDRSettingsImpl();
        selfSettings.setAll(fdrSettings);
        selfSettings.setCrosslinkTypeFilter(FDRSettings.CrosslinkType.SELF);

        MaximisingStatus selfStatus = maximise(selfSettings, level, false, stateUpdate);

        // Capture protein groups that survived round 1's protein-group FDR.
        // These are the groups with validated self-link evidence; filteredResults()
        // returns exactly this set from the MaximisingStatus result.
        selfSupportedProteinGroups = new HashSet<>();
        if (selfStatus != null && selfStatus.result != null
                && selfStatus.result.getProteinGroupFDR() != null) {
            for (ProteinGroup pg : selfStatus.result.getProteinGroupFDR().filteredResults()) {
                selfSupportedProteinGroups.add(pg);
            }
        }

        // --- Round 2: between-only, maximise Between link/PPI count ---
        // calculateProteinGroupFDR will clear self-support flags for groups not in
        // selfSupportedProteinGroups (see Change 3 above).
        FDRSettingsImpl betweenSettings = new FDRSettingsImpl();
        betweenSettings.setAll(fdrSettings);
        betweenSettings.setCrosslinkTypeFilter(FDRSettings.CrosslinkType.BETWEEN);

        MaximisingStatus betweenStatus;
        try {
            betweenStatus = maximise(betweenSettings, level, true, stateUpdate);
        } finally {
            // Clean up: restore shared state for subsequent normal calculateFDR calls
            selfSupportedProteinGroups = null;
        }

        // --- Merge and return ---
        if (selfStatus == null || betweenStatus == null) {
            return null;
        }
        DualMaximisingStatus dual = new DualMaximisingStatus();
        dual.self = selfStatus;
        dual.between = betweenStatus;
        dual.result = mergeSelfBetweenResults(selfStatus.result, betweenStatus.result);
        dual.result.setSelfBoostStatus(selfStatus);
        dual.result.setBetweenBoostStatus(betweenStatus);
        return dual;
    }

    /**
     * Merges a single result-level from two dual-boosting branches.
     * Groups whose name does not contain "between" (case-insensitive) are
     * taken from {@code selfLevel}; groups whose name contains "between" are
     * taken from {@code betweenLevel}. Because those name-filters are mutually
     * exclusive the merge path (when a group name appears in both filtered
     * sets) is unreachable in practice, but is kept for correctness in case
     * group naming ever changes: a new combined {@link SubGroupFdrInfo} is
     * built without mutating either input.
     */
    private <T extends FDRSelfAdd> FDRResultLevel<T> mergeSelfBetween(FDRResultLevel<T> selfLevel, FDRResultLevel<T> betweenLevel) {
        FDRResultLevel<T> merged = new FDRResultLevel<>();
        int within = 0, between = 0, linear = 0;

        // Non-"between" groups come from the self round
        for (SubGroupFdrInfo<T> g : selfLevel.getGroups()) {
            if (!g.fdrGroup.toLowerCase().contains("between")) {
                merged.addGroup(g);
                within += g.within;
                between += g.between;
                linear += g.linear;
            }
        }

        // "Between"-named groups come from the between round;
        // if a same-named group was already added from self, merge rather than overwrite
        for (SubGroupFdrInfo<T> bg : betweenLevel.getGroups()) {
            if (!bg.fdrGroup.toLowerCase().contains("between"))
                continue;
            SubGroupFdrInfo<T> sg = merged.getGroup(bg.fdrGroup);
            if (sg == null) {
                merged.addGroup(bg);
            } else {
                // Build a combined group without mutating either input
                SubGroupFdrInfo<T> combined = new SubGroupFdrInfo<>();
                combined.fdrGroup = sg.fdrGroup;
                combined.targetFDR = sg.targetFDR;
                combined.saftyfactor = sg.saftyfactor;
                combined.TCount = sg.TCount;
                combined.DCount = sg.DCount;
                combined.lowerFDR = sg.lowerFDR;
                combined.higherFDR = sg.higherFDR;
                combined.firstPassingFDR = sg.firstPassingFDR;
                combined.TT = sg.TT + bg.TT;
                combined.TD = sg.TD + bg.TD;
                combined.DD = sg.DD + bg.DD;
                combined.resultTT = sg.resultTT + bg.resultTT;
                combined.resultTD = sg.resultTD + bg.resultTD;
                combined.resultDD = sg.resultDD + bg.resultDD;
                combined.inputCount = sg.inputCount + bg.inputCount;
                combined.resultCount = sg.resultCount + bg.resultCount;
                combined.within = sg.within + bg.within;
                combined.between = sg.between + bg.between;
                combined.linear = sg.linear + bg.linear;
                combined.results = new HashedArrayList<>(sg.results);
                for (T e : bg.results) {
                    if (!combined.results.contains(e))
                        combined.results.add(e);
                }
                combined.filteredResult = new HashedArrayList<>(sg.filteredResult);
                for (T e : bg.filteredResult) {
                    if (!combined.filteredResult.contains(e))
                        combined.filteredResult.add(e);
                }
                merged.addGroup(combined);
            }
            within += bg.within;
            between += bg.between;
            linear += bg.linear;
        }

        merged.setWithin(within);
        merged.setBetween(between);
        merged.setLinear(linear);
        return merged;
    }

    /**
     * Merges the result of a self-optimised and a between-optimised dual
     * boosting run into a single {@link FDRResult}: Self/linear/LinearSelf
     * groups come from {@code self}, Between(-only) groups come from
     * {@code between}.
     */
    private FDRResult mergeSelfBetweenResults(FDRResult self, FDRResult between) {
        FDRResult merged = new FDRResult();
        ArrayList<PSM> mergedInput = new ArrayList<>(self.getInput());
        mergedInput.addAll(between.getInput());
        merged.setInput(mergedInput);
        merged.setMinPeptideLength(self.getMinPeptideLength());
        merged.setMaximumProteinAmbiguity(self.getMaximumProteinAmbiguity());
        merged.setMaximumLinkAmbiguity(self.getMaximumLinkAmbiguity());
        merged.setUniquePSMs(self.isUniquePSMs());
        merged.setReportFactor(self.getReportFactor());
        merged.setExcludedGroups(new ArrayList<>(self.getExcludedGroups()));
        merged.getExcludedGroups().addAll(between.getExcludedGroups());
        merged.setPsmFDR(mergeSelfBetween(self.getPsmFDR(), between.getPsmFDR()));
        merged.setPeptidePairFDR(mergeSelfBetween(self.getPeptidePairFDR(), between.getPeptidePairFDR()));
        merged.setProteinGroupFDR(mergeSelfBetween(self.getProteinGroupFDR(), between.getProteinGroupFDR()));
        merged.setProteinGroupLinkFDR(mergeSelfBetween(self.getProteinGroupLinkFDR(), between.getProteinGroupLinkFDR()));
        merged.setProteinGroupPairFDR(mergeSelfBetween(self.getProteinGroupPairFDR(), between.getProteinGroupPairFDR()));
        return merged;
    }

    protected <T extends FDRSelfAdd> double getHighestSubGroupInputFDR(Collection<SubGroupFdrInfo<T>> c) {
        double maxInFDR = 0;
        for (SubGroupFdrInfo g : c) {
            double ginfdr = (g.TD - g.DD) / (double) g.TT;
            if (maxInFDR < ginfdr) {
                maxInFDR = ginfdr;
            }
        }
        return maxInFDR;
    }

    /**
     * @return the numberFormat
     */
    public NumberFormat getNumberFormat() {
        return numberFormat;
    }

    /**
     * @param numberFormat the numberFormat to set
     */
    public void setNumberFormat(NumberFormat numberFormat) {
        this.numberFormat = numberFormat;
    }

    public void stopMaximizing() {
        stopMaximizing = true;
    }

    public void cleanup() {

    }

    /**
     * group between links by both proteins beeing observed with self-links
     *
     * @return the setGroupLinksByHasInternal
     */
    public boolean groupLinksByHasInternal() {
        return groupLinksByHasInternal;
    }

    /**
     * group between links by both proteins beeing observed with self-links
     *
     * @param groupLinksByHasInternal the setGroupLinksByHasInternal to set
     */
    public void setGroupLinksByHasInternal(boolean groupLinksByHasInternal) {
        this.groupLinksByHasInternal = groupLinksByHasInternal;
    }

    /**
     * group between PPIs by both proteins beeing observed with self-links
     *
     * @return the groupPPIByHasInternal
     */
    public boolean groupPPIByHasInternal() {
        return groupPPIByHasInternal;
    }

    /**
     * group between PPIs by both proteins beeing observed with self-links
     *
     * @param groupPPIByHasInternal the groupPPIByHasInternal to set
     */
    public void setGroupPPIByHasInternal(boolean groupPPIByHasInternal) {
        this.groupPPIByHasInternal = groupPPIByHasInternal;
    }

    /**
     * group between PeptidePairs by both proteins beeing observed with
     * self-links
     *
     * @return the groupPepPairByHasInternal
     */
    public boolean groupPepPairByHasInternal() {
        return groupPepPairByHasInternal;
    }

    /**
     * group between PeptidePairs by both proteins beeing observed with
     * self-links
     *
     * @param groupPepPairByHasInternal the groupPepPairByHasInternal to set
     */
    public void setGroupPepPairByHasInternal(boolean groupPepPairByHasInternal) {
        this.groupPepPairByHasInternal = groupPepPairByHasInternal;
    }

    /**
     * group between PeptidePairs by both proteins beeing observed with
     * self-links
     *
     * @param groupByrun
     */
    public void setGroupPSMsByRun(boolean groupByrun) {
        this.groupPSMsByRun = groupByrun;
    }

    /**
     * group between PeptidePairs by both proteins beeing observed with
     * self-links
     *
     * @param groupByrun
     */
    public boolean groupPSMsByRun() {
        return this.groupPSMsByRun;
    }

    /**
     * do we have PSMs with crosslinker-stubs. Basically do we have a ms2
     * cleavable crosslinker search.
     *
     * @return the stubsFound
     */
    public boolean stubsFound() {
        return stubsFound;
    }

    /**
     * do we have PSMs with crosslinker-stubs. Basically do we have a ms2
     * cleavable crosslinker search.
     *
     * @param stubsFound the stubsFound to set
     */
    public void stubsFound(boolean stubsFound) {
        this.stubsFound = stubsFound;
    }

    /**
     * psms that passed some form of prefilter
     *
     * @return the prefilteredPSMs
     */
    public ArrayList<PSM> getPrefilteredPSMs() {
        return prefilteredPSMs;
    }

    /**
     * psms that passed some form of prefilter
     *
     * @param prefilteredPSMs the prefilteredPSMs to set
     */
    public void setPrefilteredPSMs(ArrayList<PSM> prefilteredPSMs) {
        this.prefilteredPSMs = prefilteredPSMs;
    }

    public MZIdentMLOwner getOwner() {
        return this.mzid_owner;
    }
    
    
}
