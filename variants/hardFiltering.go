package variants

import (
	"fmt"
	"github.com/gmaffy/genome-whisperer/utils"
	"strings"
)

func GetVariantType(vcf string, varType string, gatkLogLevel string, verbose bool) (string, error) {
	var varVCF string
	if strings.HasSuffix(vcf, ".vcf.gz") {
		suf := fmt.Sprintf(".%s.vcf.gz", varType)
		varVCF = strings.TrimSuffix(vcf, ".vcf.gz") + suf
	} else if strings.HasSuffix(vcf, ".vcf") {
		suf := fmt.Sprintf(".%s.vcf.gz", varType)
		varVCF = strings.TrimSuffix(vcf, ".vcf") + suf
	} else {
		fmt.Println("vcf file must be in vcf or vcf.gz format")
		return "", fmt.Errorf("vcf file must be in vcf or vcf.gz format")
	}

	cmdStrHap := fmt.Sprintf(`gatk SelectVariants -V %s --select-type-to-include %s -O %s --verbosity %s`, vcf, varType, varVCF, gatkLogLevel)

	var err error
	if verbose {
		err = utils.RunBashCmdVerbose(cmdStrHap)
	} else {
		err = utils.RunBashCmd(cmdStrHap)
	}
	if err != nil {
		return "", err
	}
	fmt.Printf("%s created\n", varVCF)
	return varVCF, nil
}
