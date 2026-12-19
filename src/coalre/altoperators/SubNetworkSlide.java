package coalre.altoperators;

import coalre.operators.DivertSegmentOperator;

import beast.base.core.Description;
import beast.base.core.Input;
import beast.base.util.Randomizer;
import coalre.network.Network;
import coalre.network.NetworkEdge;
import coalre.network.NetworkNode;

import java.text.DecimalFormat;
import java.util.ArrayList;
import java.util.BitSet;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;


/**
 * Implements the subnet slide move. General workflow:
 * 1. Choose an edge to move and a child it will carry
 * 2. Make a copy of subnet starting with this child edge
 * 3. Attach a new coppy to the new parent with randomly drawn height
 * 4. Rearrange segments
 * 5. Delete subnet starting at the child in the old position
 */
@Description("Moves the height of an internal node along the branch. " +
        "If it moves up, it can exceed the root and become a new root. " +
        "If it moves down, it may need to make a choice which branch to " +
        "slide down into.")
public class SubNetworkSlide extends DivertSegmentOperator {

    final public Input<Double> sizeInput = new Input<>("size", "size of the slide, default 1.0", 1.0);
    final public Input<Boolean> gaussianInput = new Input<>("gaussian", "Gaussian (=true=default) or uniform delta", true);
    final public Input<Boolean> optimiseInput = new Input<>("optimise", "flag to indicate that the scale factor is automatically changed in order to achieve a good acceptance rate (default true)", true);
    final public Input<Double> limitInput = new Input<>("limit", "limit on step size, default disable, " +
            "i.e. -1. (when positive, gets multiplied by network-height/log2(n-taxa).", -1.0);
    
	public Input<Boolean> randomlySampleAttachmentEdgeInput = new Input<>("randomlySampleAttachmentEdge",
			"Randomly sample edge to attach to", true);
	
	public Input<Boolean> useEdgeLengthInput = new Input<>("useEdgeLength",
			"Use edge length to scale the size of the move", false);


    // shadows size
    double size;
    private double limit;

	@Override
	public void initAndValidate() {
		super.initAndValidate();

        size = sizeInput.get();
        limit = limitInput.get();
	}

	@Override
	public double networkProposal() {
//		System.out.println(network);

		double logHR = 0.0;
		
		List<NetworkEdge> edges = networkEdges.stream()
				.filter(e -> !e.isRootEdge())
//				.filter(e -> e.parentNode.isReassortment())
//				.filter(e -> e.hasSegments.cardinality() >= 1)
				.collect(Collectors.toList());

		if (edges.isEmpty()) {
			return Double.NEGATIVE_INFINITY; // no valid edges to slide
		}

		NetworkEdge iEdge = edges.get(Randomizer.nextInt(edges.size()));
		
		NetworkNode iParent = iEdge.parentNode;
		NetworkNode iChild = iEdge.childNode;
		
		double delta;
		double logForwardDeltaProb;
		if (useEdgeLengthInput.get()) {
	        delta = Math.abs(getDelta(iEdge.getLength()));        
	        logForwardDeltaProb = getLogDeltaProb(delta, iEdge.getLength());
		}else {
			delta = Math.abs(getDelta(1.0));
			logForwardDeltaProb = getLogDeltaProb(delta, 1.0);
		}
        // get all potential reattachment Edges
        Map<NetworkEdge, Double> targetEdges = new HashMap<>();
        List<NetworkEdge> visited = new ArrayList<>();
        if (!iEdge.isRootEdge() && iParent.isReassortment()) {
        	
        	NetworkEdge iParentEdge = iParent.getParentEdges().get(Randomizer.nextInt(2));            	
       	
    		double maxHeight = iParentEdge.parentNode.getHeight();
    		double minHeight = 0;
        	
    		
        	// get the other pare
        	getTargetEdgesUp(getSpouseEdge(iParentEdge), delta, maxHeight, minHeight, targetEdges, visited);
        	getTargetEdgesDown(iEdge, delta, maxHeight, minHeight, targetEdges, visited);  
        	
    		// keep the current segments of edge i 
    		final BitSet iParentSegs = (BitSet) iParentEdge.hasSegments.clone();
   	
        	// if list is empty return negative infinity
			if (targetEdges.isEmpty()) {
				return Double.NEGATIVE_INFINITY; // no valid targets
			}
			
        	
			logHR -= Math.log(1.0/targetEdges.size());  
        	
        	// randomly select an edge
            List<NetworkEdge> potentialNewTargets = targetEdges.keySet().stream().collect(Collectors.toList());        
    		NetworkEdge jEdge = potentialNewTargets.get(Randomizer.nextInt(potentialNewTargets.size()));
    		// keep the current segments of edge i 
			if (jEdge == iParentEdge.childNode.getChildEdges().get(0) || jEdge == getSpouseEdge(iParentEdge)) {
				// change the height of jParent, as it is a reassortment event, no trees will be affected
				iParent.setHeight(targetEdges.get(jEdge));
			}else {			

				// check if the move is up or down
				boolean down = false;
				if (targetEdges.get(jEdge) < iParentEdge.parentNode.getHeight()) {
		            // check that jEdge has all segments in iSegs
					for (int i = 0; i < iParentSegs.length(); i++) {
						if (iParentSegs.get(i) && !jEdge.hasSegments.get(i)) {
							return Double.NEGATIVE_INFINITY; // cannot move segments that are not present in jEdge
						}
					}	
					down = true;
				}
				
				// remove iParentEdge from child node
				NetworkEdge grandChildEdge = iParentEdge.childNode.getChildEdges().get(0);
				NetworkEdge otherParentEdge = getSpouseEdge(iParentEdge);
				NetworkNode uncle = otherParentEdge.parentNode;
								
								
				Integer[] treeChildNodeList = new Integer[network.getSegmentCount()];
				getTreeNodesDown(iParentEdge, iParentSegs, treeChildNodeList);

				logHR -= addSegmentsToAncestors(otherParentEdge, iParentSegs);
				logHR += removeSegmentsFromAncestors(iParentEdge, iParentSegs);
				
				
//	    		System.out.println(network.getExtendedNewick());

				
				if (reconnectSegmentTrees(treeChildNodeList, otherParentEdge, iParentSegs)) {
					return Double.NEGATIVE_INFINITY;
				}
				

				
				uncle.removeChildEdge(otherParentEdge);
				iParentEdge.childNode.removeChildEdge(grandChildEdge);
				uncle.addChildEdge(grandChildEdge);

				// read to jEdge
				NetworkNode newParent = jEdge.parentNode;
				
				newParent.removeChildEdge(jEdge);
				newParent.addChildEdge(otherParentEdge);
				iParentEdge.childNode.addChildEdge(jEdge);
				iParentEdge.childNode.setHeight(targetEdges.get(jEdge));

				otherParentEdge.hasSegments = (BitSet) jEdge.hasSegments.clone();
				
//				iParentSegs.and(jEdge.hasSegments);
				treeChildNodeList = new Integer[network.getSegmentCount()];
//	    		System.out.println(network.getExtendedNewick());
				
				// make sure that the new child edge, jEdge, has all segments in iParentSegs, otherwise, return Negative Infinity
				for (int i = 0; i < iParentSegs.length(); i++) {
					if (iParentSegs.get(i) && !jEdge.hasSegments.get(i)) {
						return Double.NEGATIVE_INFINITY; // cannot move segments that are not present in jEdge
					}
				}
				
		
				getTreeNodesDown(otherParentEdge, iParentSegs, treeChildNodeList);
				logHR -= addSegmentsToAncestors(iParentEdge, iParentSegs);
				logHR += removeSegmentsFromAncestors(otherParentEdge, iParentSegs);
				
				
				if (reconnectSegmentTrees(treeChildNodeList, iParentEdge, iParentSegs))
					return Double.NEGATIVE_INFINITY;


			}

			double logReverseDeltaProb;
			if (useEdgeLengthInput.get())
				logReverseDeltaProb = getLogDeltaProb(delta, iEdge.getLength());
			else
		    	logReverseDeltaProb = getLogDeltaProb(delta, 1.0);
		    
		    // Delta probabilities cancel out if using same edge length
		    logHR += logReverseDeltaProb - logForwardDeltaProb; // This equals 0 for symmetric case


			Map<NetworkEdge, Double> reverseTargetEdges = new HashMap<>();
			List<NetworkEdge> reverseVisited = new ArrayList<>();
            getTargetEdgesUp(getSpouseEdge(iParentEdge), delta, maxHeight, minHeight, reverseTargetEdges, reverseVisited);
            getTargetEdgesDown(jEdge, delta, maxHeight, minHeight, reverseTargetEdges, reverseVisited);
                  
            
			logHR += Math.log(1.0/reverseTargetEdges.size());  

        }else{ // parent is not a reassortment event
    		// calculate the max height of the new child
    		double maxHeight = Double.POSITIVE_INFINITY;
    		double minHeight = iChild.getHeight();
        	getTargetEdgesUp(iParent.getParentEdges().get(0), delta, maxHeight, minHeight, targetEdges, visited);
        	// get the other child edge that is not iEdge
        	getTargetEdgesDown(getSisterEdge(iEdge), delta, maxHeight, minHeight, targetEdges, visited);
        	
        	logHR -= Math.log(1.0/targetEdges.size());
          				        	
            List<NetworkEdge> potentialNewTargets = targetEdges.keySet().stream().collect(Collectors.toList());        
    		NetworkEdge jEdge = potentialNewTargets.get(Randomizer.nextInt(potentialNewTargets.size()));
    		// check if jEdge is either the same as iParent.getParentEdges().get(0) or getSisterEdge(iEdge)  		
    			
    		
			if (jEdge == iParent.getParentEdges().get(0) || jEdge == getSisterEdge(iEdge)) {
				// change the height of jParent, but no topological changes
				iParent.setHeight(targetEdges.get(jEdge));
				if (iParent.segmentIndices != null && iParent.isCoalescence()) {
					for (int i = 0; i < iParent.segmentIndices.length; i++) {
						if (iParent.getChildEdges().get(0).hasSegments.get(i)
								&& iParent.getChildEdges().get(1).hasSegments.get(i)) {
							segmentTrees.get(i).getNode(iParent.segmentIndices[i]).setHeight(targetEdges.get(jEdge));
						}	
					}
				}
			}else {
	    		// keep the current segments of edge i 
	    		final BitSet iSegs = (BitSet) iEdge.hasSegments.clone();
	    		//topology will change
	    		Integer[] treeChildNodeList = new Integer[network.getSegmentCount()];
	    		getTreeNodesDown(iEdge, iSegs, treeChildNodeList);
	    		// remove iSegs from iEdge
	    		logHR += removeSegmentsFromAncestors(iEdge, iSegs);	
	    		
	    		// check if parent edge is the root edge
    			NetworkEdge parentEdge = iParent.getParentEdges().get(0);
	    		if (parentEdge.isRootEdge()) {
		    		NetworkEdge sibEdge = getSisterEdge(iEdge);
		    		iParent.removeChildEdge(sibEdge);
		    		network.setRootEdge(sibEdge);
		    		
		    		NetworkNode newGrandParent = jEdge.parentNode;
		    		newGrandParent.removeChildEdge(jEdge);
		    		newGrandParent.addChildEdge(parentEdge);
		    		iParent.addChildEdge(jEdge);
		    		parentEdge.hasSegments = (BitSet) jEdge.hasSegments.clone();
	    		}else {
	    			NetworkNode grandParent = parentEdge.parentNode;	    				    			
		    		NetworkEdge sibEdge = getSisterEdge(iEdge);
		    		
		    		// reattach the sibling edge to the grandparent
		    		grandParent.removeChildEdge(parentEdge);
		    		
		    		iParent.removeChildEdge(sibEdge);		    		
		    		grandParent.addChildEdge(sibEdge);
		    		
		    		// ensure that the parent Edge has the same segments as jEdge
		    		parentEdge.hasSegments = (BitSet) jEdge.hasSegments.clone();
		    		 
		    		// readd to jEdge
		    		if (!jEdge.isRootEdge()) {
			    		NetworkNode newGrandParent = jEdge.parentNode;
			    		newGrandParent.removeChildEdge(jEdge);
			    		newGrandParent.addChildEdge(parentEdge);
			    		iParent.addChildEdge(jEdge);	
		    		}else {
			    		iParent.addChildEdge(jEdge);
			    		network.setRootEdge(parentEdge);
		    		}
	    		}  
	    		iEdge.parentNode.setHeight(targetEdges.get(jEdge));
	    		logHR -= addSegmentsToAncestors(iEdge, iSegs);
	    		
	    		
	    		if (reconnectSegmentTrees(treeChildNodeList, iEdge, iSegs))
	    			return Double.NEGATIVE_INFINITY;
	    		
			}
			
			
			Map<NetworkEdge, Double> reverseTargetEdges = new HashMap<>();
			List<NetworkEdge> reverseVisited = new ArrayList<>();
			getTargetEdgesUp(iEdge.parentNode.getParentEdges().get(0), delta, maxHeight, minHeight, reverseTargetEdges, reverseVisited);
			getTargetEdgesDown(getSisterEdge(iEdge), delta, maxHeight, minHeight, reverseTargetEdges, reverseVisited);  
			
			
			logHR += Math.log(1.0/reverseTargetEdges.size());  
			
        }
        
//        System.out.println(network);
//        System.out.println("logHR: " + logHR);
		return logHR;
	}
	
	 
    private void getTargetEdgesUp(NetworkEdge edge, double delta, double maxHeight, double minHeight, Map<NetworkEdge, Double> targetEdges, List<NetworkEdge> visited) {
    	// initalize map
      
  		if (edge.isRootEdge()) {
			double newHeight = edge.childNode.getHeight() + delta;
			if (newHeight > maxHeight)
				return; // no valid targets

			targetEdges.put(edge, newHeight);			
			return;
		}        
  		
  		// check if targetEdges contains edge already
  		if (visited.contains(edge))
  			return;
  		visited.add(edge);
		
        // get the difference between the current height and the new height
        delta -= edge.getLength();
		if (delta <= 0.0) {
			double newHeight = edge.childNode.getHeight() + delta + edge.getLength();
			if (newHeight > maxHeight)
				return; // no valid targets
			targetEdges.put(edge, newHeight);			
			return; 
		} else {
			// proceed to the next event
			if (edge.parentNode.isReassortment()) {
				// if reassortment, follow both parents
				getTargetEdgesUp(edge.parentNode.getParentEdges().get(0), delta, maxHeight, minHeight, targetEdges, visited);
				getTargetEdgesUp(edge.parentNode.getParentEdges().get(1), delta, maxHeight, minHeight, targetEdges, visited);				
			} else {
				// else it is a coalescent event
				getTargetEdgesUp(edge.parentNode.getParentEdges().get(0), delta, maxHeight, minHeight, targetEdges, visited);
//				targetEdges.putAll(getTargetEdgesDown(getSisterEdge(edge), delta, maxHeight, minHeight));
			}
		}
		return;
	}

	
    private void getTargetEdgesDown(NetworkEdge edge, double delta, double maxHeight, double minHeight, Map<NetworkEdge, Double> targetEdges, List<NetworkEdge> visited) {
        // get the difference between the current height and the new height
        delta -= edge.getLength();
        // check if targetEdges contains edge already
        if (visited.contains(edge))
        	return;
        
        visited.add(edge);
        
        if (delta <= 0.0) {
        	double newHeight = edge.parentNode.getHeight() - delta - edge.getLength();
            if (newHeight < minHeight)
            	return; // no valid targets
            
			targetEdges.put(edge, edge.parentNode.getHeight() - (delta + edge.getLength()));
			return; 
		} else {
			// proceed to the next event
			if (edge.childNode.isLeaf()) {
				return; // no valid targets
			}else if (edge.childNode.isReassortment()) {
				// if reassortment, follow the other parent up and the child down
//				targetEdges.putAll(getTargetEdgesUp(getSpouseEdge(edge), delta, maxHeight, minHeight));
				getTargetEdgesDown(edge.childNode.getChildEdges().get(0), delta, maxHeight, minHeight, targetEdges, visited);
			} else {
				// if coalescent event, follow both children down
				getTargetEdgesDown(edge.childNode.getChildEdges().get(0), delta, maxHeight, minHeight, targetEdges, visited);
				getTargetEdgesDown(edge.childNode.getChildEdges().get(1), delta, maxHeight, minHeight, targetEdges, visited);			
			}
		}
        return;
	}

//	public double checkAncestralSegments(NetworkEdge edge) {
//    	double logHR = 0.0;
//    	
//    	NetworkNode parentNode = edge.parentNode;
//    	if (parentNode == null) {
//    		return logHR;
//    	}
//    	
//    	if (parentNode.getParentCount() > 1) {
//    		NetworkEdge parentEdge = parentNode.getParentEdges().get(0);
//    		NetworkEdge spouseEdge = parentNode.getParentEdges().get(1);
//    		
//    		BitSet segsToAdd = (BitSet)edge.hasSegments.clone();
//    		segsToAdd.andNot(parentEdge.hasSegments);
//    		segsToAdd.andNot(spouseEdge.hasSegments);
//    		
//    		if (!segsToAdd.isEmpty()) {
//    			if (Randomizer.nextBoolean()) {
//    				logHR -= addSegmentsToAncestors(parentEdge, segsToAdd);
//    			} else {
//    				logHR -= addSegmentsToAncestors(spouseEdge, segsToAdd);
//    			}
//    		}
//    		
//    		BitSet segsToRemoveParent = (BitSet)parentEdge.hasSegments.clone();
//    		segsToRemoveParent.andNot(edge.hasSegments);
//    		if (!segsToRemoveParent.isEmpty()) {
//    			logHR += removeSegmentsFromAncestors(parentEdge, segsToRemoveParent);
//    		}
//    		
//    		BitSet segsToRemoveSpouse= (BitSet)spouseEdge.hasSegments.clone();
//    		segsToRemoveSpouse.andNot(edge.hasSegments);
//    		if (!segsToRemoveSpouse.isEmpty()) {
//    			logHR += removeSegmentsFromAncestors(spouseEdge, segsToRemoveSpouse);
//    		}
//	
//    	} else {
//    		NetworkEdge parentEdge = parentNode.getParentEdges().get(0);
//    		BitSet segsToAdd = (BitSet)edge.hasSegments.clone();
//    		segsToAdd.andNot(parentEdge.hasSegments);
//    		
//    		if (!segsToAdd.isEmpty()) {
//    			logHR -= addSegmentsToAncestors(parentEdge, segsToAdd);
//    		}
//    		
//    		BitSet segsToRemoveParent = (BitSet)parentEdge.hasSegments.clone();
//    		segsToRemoveParent.andNot(edge.hasSegments);
//    		if (!segsToRemoveParent.isEmpty()) {
//    			logHR += removeSegmentsFromAncestors(parentEdge, segsToRemoveParent);
//    		}
//    	}
//    	return logHR;
//    }
//	
//	
//    double removeReassortmentEdge(NetworkEdge edgeToRemove) {
//        double logHR = 0.0;
//
//        network.startEditing(this);
//
//        NetworkNode nodeToRemove = edgeToRemove.childNode;
//        NetworkEdge edgeToRemoveSpouse = getSpouseEdge(edgeToRemove);
//        NetworkNode edgeToRemoveSpouseParent = edgeToRemoveSpouse.parentNode;
//
//        // Divert segments away from chosen edge
//        BitSet segsToDivert = (BitSet) edgeToRemove.hasSegments.clone();
//        logHR -= addSegmentsToAncestors(edgeToRemoveSpouse, segsToDivert);
//        logHR += removeSegmentsFromAncestors(edgeToRemove, segsToDivert);
//               
//
//        // Remove edge and associated nodes
//        NetworkEdge edgeToExtend = nodeToRemove.getChildEdges().get(0);
//        nodeToRemove.removeChildEdge(edgeToExtend);
//        nodeToRemove.removeParentEdge(edgeToRemove);
//        nodeToRemove.removeParentEdge(edgeToRemoveSpouse);
//        edgeToRemoveSpouseParent.removeChildEdge(edgeToRemoveSpouse);
//        edgeToRemoveSpouseParent.addChildEdge(edgeToExtend);
//
//        NetworkNode secondNodeToRemove = edgeToRemove.parentNode;
//        NetworkEdge secondEdgeToExtend = getSisterEdge(edgeToRemove);
//
//        secondNodeToRemove.removeChildEdge(secondEdgeToExtend);
//        secondNodeToRemove.removeChildEdge(edgeToRemove);
//
//        if (secondNodeToRemove.getParentEdges().get(0).isRootEdge()) {
//            network.setRootEdge(secondEdgeToExtend);
//
//        } else {
//            NetworkEdge secondNodeToRemoveParentEdge = secondNodeToRemove.getParentEdges().get(0);
//            NetworkNode secondNodeToRemoveParent = secondNodeToRemoveParentEdge.parentNode;
//            secondNodeToRemoveParent.removeChildEdge(secondNodeToRemoveParentEdge);
//            secondNodeToRemove.removeParentEdge(secondNodeToRemoveParentEdge);
//
//            secondNodeToRemoveParent.addChildEdge(secondEdgeToExtend);
//        }
//
//        if (!networkTerminatesAtMRCA())
//            return Double.NEGATIVE_INFINITY;
//
//        return logHR;
//    }
//    
//

    private double getDelta() {
        if (!gaussianInput.get()) {
            return (Randomizer.nextDouble() * size) - (size / 2.0);
        } else {
            return Randomizer.nextGaussian() * size;
        }
    }
   
    /**
     * Simple (but probably too expensive) check for a kind of invalid network
     * which can result from an edge deletion operation: one in which the
     * network posesses nontrivial structure above the MRCA. (I.e. the MRCA
     * is not the root.)
     *
     * @return true if the network terminates at the true MRCA. (I.e. is valid.)
     */
    protected boolean networkTerminatesAtMRCA() {
        List<NetworkNode> sortedNodes = new ArrayList<>(network.getNodes());
        sortedNodes.sort(Comparator.comparingDouble(NetworkNode::getHeight));
        List<NetworkNode> sampleNodes = sortedNodes.stream().filter(NetworkNode::isLeaf).collect(Collectors.toList());
        double maxSampleHeight = sampleNodes.get(sampleNodes.size()-1).getHeight();

        int lineages = 0;
        for (NetworkNode node : sortedNodes) {
            switch(node.getChildEdges().size()) {
                case 2:
                    // Coalescence

                    lineages -= 1;
                    break;

                case 1:
                    // Reassortment

                    if (lineages < 2 && node.getHeight() > maxSampleHeight)
                        return false;

                    lineages += 1;
                    break;

                case 0:
                    // Sample

                    lineages += 1;
                    break;
            }
        }

        return true;
    }
    
    private double getDelta(double edgeLength) {
        double effectiveSize = size * edgeLength;
        
        if (!gaussianInput.get()) {
            return (Randomizer.nextDouble() * effectiveSize) - (effectiveSize / 2.0);
        } else {
            return Randomizer.nextGaussian() * effectiveSize;
        }
    }

    private double getLogDeltaProb(double delta, double edgeLength) {
        double effectiveSize = size * edgeLength;
        
        if (!gaussianInput.get()) {
            if (Math.abs(delta) <= effectiveSize / 2.0) {
                return -Math.log(effectiveSize);
            } else {
                return Double.NEGATIVE_INFINITY;
            }
        } else {
            double variance = effectiveSize * effectiveSize;
            return -0.5 * Math.log(2 * Math.PI * variance) - (delta * delta) / (2 * variance);
        }
    }

    
    /**
     * automatic parameter tuning *
     */
    @Override
    public void optimize(final double logAlpha) {
        if (optimiseInput.get()) {
            double delta = calcDelta(logAlpha);

            delta += Math.log(size);
            final double f = Math.exp(delta);
            if( limit > 0 ) {
                final Network network = networkInput.get();
                final double h = network.getRootEdge().childNode.getHeight();
                final double k = Math.log(network.getLeafNodes().size()) / Math.log(2);
                final double lim = (h / k) * limit;
                if( f <= lim ) {
                    size = f;
                }
            } else {
               size = f;
            }
        }


    }

    @Override
    public double getCoercableParameterValue() {
        return size;
    }

    @Override
    public void setCoercableParameterValue(final double value) {
        size = value;
    }
    
    @Override
    public String getPerformanceSuggestion() {
        final double prob = m_nNrAccepted / (m_nNrAccepted + m_nNrRejected + 0.0);
        final double targetProb = getTargetAcceptanceProbability();

        double ratio = prob / targetProb;

        if (ratio > 2.0) ratio = 2.0;
        if (ratio < 0.5) ratio = 0.5;

        final double newDelta = size * ratio;

        final DecimalFormat formatter = new DecimalFormat("#.###");
        if (prob < 0.10) {
            return "Try decreasing size to about " + formatter.format(newDelta);
        } else if (prob > 0.40) {
            return "Try increasing size to about " + formatter.format(newDelta);
        } else return "";
    }
}
